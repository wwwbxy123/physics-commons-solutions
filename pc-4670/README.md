# PC-4670: Obstructions to Extending the Supersymmetric $\mathrm{AdS}_3 \times_w \Sigma$ Near-Horizon Geometry

- **Problem:** PC-4670 (PC-004670) — Construction of an asymptotically $\mathrm{AdS}_5$ supersymmetric black spindle in five-dimensional minimal gauged supergravity
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-4670
- **Claim:** `partial result` (obstruction branch; see `proof.md` Section 1 for exact scope and remaining open cases)
- **Official checker:** none (`verification: expert`)

## Result Summary

For every spindle $\Sigma = \mathbb{WCP}^1_{[n_-, n_+]}$ with integers $n_- > n_+ \ge 1$ (in particular all coprime pairs), every $S^1$ period $L > 0$, every optional circle twist $\theta_0$, every $\mathrm{AdS}_5$ radius $\ell > 0$, and either horizon side (future or past), let $b = \frac{3 n_+}{2 n_- + n_+} \in (0, 1)$ and let $f, V$ be the gauge-invariant scalar and causal Killing vector bilinears ($V^2 = -f^2$) of a nontrivial Killing spinor.

1. **Near-horizon obstruction (Theorem 1, Corollary 1):** Under Condition (A) (automatic when $(g, F)$ is orbifold-$(C^2, C^0)$ in Gaussian null coordinates up to $r = 0$), if $f = o(|r|^{1+\alpha})$ for some $\alpha > k_*(b) \in (0, 1)$ (in particular, whenever $(g, F)$ is orbifold-$(C^2, C^1)$ in GNC up to $r = 0$, giving $f = O(r^2)$, and hence for every orbifold-smooth horizon) and $f$ does not change sign on a punctured one-sided collar of $\mathcal{H}$, then $f \equiv 0$ on an open one-sided collar of $\mathcal{H}$. Thus no such extension has $V$ strictly timelike outside $\mathcal{H}$, with no symmetry, stationarity, separability, real-analyticity, or asymptotic assumption.
2. **Global propagation and asymptotic exclusions (Theorem 2, Corollary 2):** On a connected regular exterior $M_{\mathrm{reg}}$, $f \equiv 0$ propagates globally if $g$ is real-analytic, or if $f$ is sign-definite and at each zero some Killing vector normalizing $V$ is non-orthogonal to $V$ (covering both a globally timelike Killing vector and a toric exterior with $\det g(K_\alpha, K_\beta) < 0$ away from the axes); otherwise, for sign-definite $f$, every point of $\partial\{f = 0\} \cap M_{\mathrm{reg}}$ lies on a smooth locally embedded degenerate Killing horizon of $V$. Independently of horizon regularity, a globally null ($f \equiv 0$) asymptotically globally $\mathrm{AdS}_5$ end (falloff $O(e^{-\delta s})$, $\delta > 3$, allowing optional Hopf-axis conical defects of periods $2\pi/p_1, 2\pi/p_2$) forces $V$ to approach a rank-2 nilpotent $A \in \mathfrak{so}(2,4)$ ($A^2 = 0$), excluding any normalizing boundary-timelike Killing vector, any normalizing $U(1)^2$ rotational symmetry, and any pair of Hopf-axis conical defects with $p_1^{-1}, p_2^{-1} \notin \mathbb{Z}$ (in particular, any conical deficits $p_1, p_2 > 1$). Separately, for an $\mathrm{AlAdS}_5$ end with a closed connected oriented effective spacelike boundary 2-orbifold $\Sigma_\infty$ on which $V^{(0)}$ is null, nowhere vanishing, and orthogonal to $T\Sigma_\infty$, we prove $\frac{1}{2\pi}\int_{\Sigma_\rho} F_{\mathrm{F}} = \pm \frac{1}{2}\chi(\Sigma_\infty)$, ruling out $\Sigma_\infty \cong \mathbb{WCP}^1_{[n_-, n_+]}$ cobordant to $\Sigma$ (even without $f \equiv 0$ or horizon regularity).
3. **Sign-changing $f$ (Theorem 3):** Any nonzero leading mode $f = |r|^{k+1}\Delta_k + o(|r|^{k+1})$ with $k > k_*(b)$ must change sign on $H$; for $k \ge 1$ it is independent of $x^1$; for $k = 1$ it is also independent of $z$ and requires $\lambda_n(b) = 2$ ($n \ge 2$), excluded whenever $b^3 + 3b^2 + 15b - 3 \ge 0$ (in particular all $n_- \le 7 n_+$); for integer $k \ge 1$, a nonzero $z$-average requires $\lambda_n(b) = k(k+1)$ ($n \ge k+1$), excluded whenever $y_3 - y_2 \ge \frac{9k}{4(k+2)}$ (e.g. $1 \le k \le 11$ for $(n_-, n_+) = (2, 1)$).
4. **Critical exponent and exact leading-order toric Kähler base (Propositions 1–2):** The horizon operator $L_k$ intertwines with the Heun-type operator $H_k \psi = (q\psi')' + 9k(k+1)\psi$, giving $k_*(b) = \frac{1}{2}(-1 + \sqrt{1 + 4\lambda_1(b)}) \in (0, 1)$ (with exact Sturm-certified six-digit enclosures for six spindles, e.g. $k_*(3/5) \in (0.903928, 0.903929)$ for $(2, 1)$). At $k = k_*(b)$ we give the explicit toric Kähler base on $\{x_2 > 0\}$ (Abreu slopes $2/n_+$ and $2/n_-$), which is the leading-order base of a hypothetical non-smooth toric timelike mode and solves all 5D timelike supersymmetry, Einstein, and Maxwell–Chern–Simons equations identically (with $g_{11} = 0$, not asymptotically $\mathrm{AdS}_5$).

Remaining open cases (non-smooth horizons with $f \sim |r|^{1+k_*(b)}$ or weaker axis regularity, sign-changing $f$ at possible Heun resonances, integer $k \ge 2$ with $m_2 \neq 0$, non-integer real $k > k_*(b)$, or non-power-law vanishing, and non-stationary/non-toric Poincaré-null $f \equiv 0$ or non-analytic null-collar configurations) are stated explicitly in `proof.md` Section 1.

## Method

In any local null-adapted chart with $V = \partial_u$, eliminating the magnetic 2-form from $df$ and $dV$ yields a gauge-invariant expression for $\star_3 B$ ($B = \hat{d}\beta - \beta \wedge \partial_r \beta$) using only $f, V, X^1$. The exact Frobenius identity $\hat{d} B - \partial_r(\beta \wedge B) + 2\partial_r \beta \wedge B = 0$ produces an all-orders equation $\mathcal{L}(f) = 0$ and an adjoint 3-form identity $d_Q \Theta = -f\, dr \wedge \mathcal{M}(\psi)$ whose boundary flux on $\{\psi = 0\}$ is manifestly sign-definite. For all $f = O(r^2)$, two explicit closed-form barriers ($\phi_\alpha = 3y^2 + ay$ at $\alpha_0 = 1 - y_1/10$ and $\phi_\beta = 1 + \beta_0 \eta$) close Theorem 1 with no spectral theory; the sharp threshold $k_*(b)$ follows from Heun intertwining and strict convexity of the principal eigenvalue of $L_k$. Global propagation uses a self-contained Hopf/Bony barrier lemma; the $\mathrm{AdS}_5$ null-class exclusion uses $\mathfrak{so}(2,4)$ Killing transport; the $\mathrm{AlAdS}_5$ flux bound uses the $\mathrm{spin}^c$ determinant-bundle 2-form $\Omega = X^2 + i X^3$ and Stokes' theorem.

## Files

- `README.md` — this overview and reproduction instructions
- `proof.md` — complete, self-contained proof and references
- `verify.py` — standalone offline exact verifier (imports only `__future__`, `itertools`, `sys`, `flint`, and `sympy`; zero user-level float literals, zero `assert` statements, zero network/filesystem access; instrumented run recorded 0 finite SymPy `Float` constructions and 0 free-symbol `evalf` calls, alongside SymPy's internal non-finite `Float` and constant-only `evalf` calls noted in `log.md`)
- `check_output.txt` — exact stdout of `verify.py` (1,788 exact checks; byte-identical across all four replay modes below)
- `log.md` — UTC-timestamped work log (literature/collision checks, derivation, and verification)
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` (with explicit placeholders left unfilled and consent boxes unchecked)

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From a directory containing `verify.py`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

All four replay commands (`-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`; note `-I` implies `-E` and ignores `PYTHONHASHSEED`) produce output byte-identical to `check_output.txt`.

## Sources Used

Only arXiv TeX sources (plus arXiv/INSPIRE/Crossref metadata) were inspected; publisher PDFs were not separately opened.

- [1] Lucietti, Ntokos, Ovchinnikov (2022), *Class. Quantum Grav.* 39, 245006, DOI: 10.1088/1361-6382/aca193 | https://arxiv.org/abs/2208.00896v2
- [2] Lucietti, Ntokos, Ovchinnikov (2024), *JHEP* 05 (2024) 062, DOI: 10.1007/JHEP05(2024)062 | https://arxiv.org/abs/2311.06124v2
- [3] Ferrero, Gauntlett, Pérez Ipiña, Martelli, Sparks (2021), *Phys. Rev. Lett.* 126, 111601, DOI: 10.1103/PhysRevLett.126.111601 | https://arxiv.org/abs/2011.10579v2
- [4] Kunduri, Lucietti, Reall (2007), *JHEP* 02 (2007) 026, DOI: 10.1088/1126-6708/2007/02/026 | https://arxiv.org/abs/hep-th/0611351v2
- [5] Gauntlett, Gutowski (2003), *Phys. Rev. D* 68, 105009, DOI: 10.1103/PhysRevD.68.105009; Erratum: *Phys. Rev. D* 70, 089901 (2004), DOI: 10.1103/PhysRevD.70.089901 | https://arxiv.org/abs/hep-th/0304064v4
- [6] Gutowski, Reall (2004), *JHEP* 02 (2004) 006, DOI: 10.1088/1126-6708/2004/02/006 | https://arxiv.org/abs/hep-th/0401042v3
- [7] Grover, Gutowski, Sabra (2014), *JHEP* 11 (2014) 027, DOI: 10.1007/JHEP11(2014)027 | https://arxiv.org/abs/1306.0017v1
- [8] Arav, Gauntlett, Roberts, Rosen (2022), *JHEP* 10 (2022) 067, DOI: 10.1007/JHEP10(2022)067 | https://arxiv.org/abs/2207.06427v2
