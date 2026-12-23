# PC-6444: Optimal interiors for the outer entropy of nonspherical normal surfaces

- **Problem:** PC-6444 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-6444)
- **Claim:** `partial result` (Q2—the catalog's sole listed "Still Open" item—is resolved unconditionally in the negative for all $D \ge 4$ and $\Lambda \le 0$; Q1 is addressed in two restricted smooth asymptotically flat settings in $4 \le D \le 8$, while general attainment in the full Lorentzian DEC class remains open)
- **Official checker:** None (`verification: expert`)

## Summary of results

1. **Non-optimality of the BNR construction (Theorem 1.1).** For every spacetime dimension $D = n + 2 \ge 4$, every $\Lambda \le 0$ (asymptotically flat $\Lambda = 0$ and asymptotically AdS $\Lambda < 0$), every $r_0 > r_h > 0$, and every smooth $Y \in C^\infty(S^n)$ with a nonzero spherical harmonic $Y_\ell$ for some $\ell \ge 2$, consider $\Sigma_\epsilon = \{t = 0,\, r = r_0(1 + \epsilon Y)\}$ in maximally extended Schwarzschild–Tangherlini(–AdS). For all sufficiently small $\epsilon \neq 0$, $\Sigma_\epsilon$ is acausal, normal, and strictly outer-minimizing, and satisfies all Bousso–Nomura–Remmen (BNR) and Engelhardt–Wall (EW) characteristic-initial-data applicability conditions on both $N_{-k}(\Sigma_\epsilon)$ and $N_{+\ell}(\Sigma_\epsilon)$. Yet both branches produce
   $$A(X_{\mathrm{BNR}}) = A(X_{\mathrm{BNR}}^+) = \Omega_n r_h^n + \epsilon^2 r_h^n \sum_{\ell=2}^{\infty} A_{2,\ell}(n, x, \kappa)\,\|Y_\ell\|_{L^2(S^n)}^2 + O(\epsilon^3)$$
   with every $A_{2,\ell} < 0$ (proved via an explicit binomial sum-of-squares representation; $A_{2,0} = A_{2,1} = 0$). For example, at $D = 4$, $x = r_0/r_h = 2$, $\ell = 2$: $A_{2,2} = -5720/49$ ($\kappa = 0$) and $-371/400$ ($\kappa = 1$). Because the exact vacuum Schwarzschild–Tangherlini(–AdS) spacetime itself is a smooth NEC/DEC-obeying completion whose unique embedded closed $C^2$ extremal (and maximin) surface homologous to $\mathcal{B}_R$ is the bifurcation sphere $\mathcal{B}_0$ of area $\Omega_n r_h^n$ (Proposition 3.1), $A(X_{\mathrm{HRT}}^{\mathrm{BNR}}) \le A(X_{\mathrm{BNR}}) < \Omega_n r_h^n \le 4G\hbar\, S^{\mathrm{(outer)}}[\Sigma_\epsilon]$.
2. **Inclusion monotonicity, mechanism, and finite-amplitude barrier (Corollary 5.2, Remarks 5.3–5.4).** The BNR-computed area and quasilocal mass fail monotonicity under inclusion. In $D = 4$, restoring the exact $O(\epsilon)$ Schwarzschild(–AdS) null shear damps the twist through $(\mathcal{D}\cdot \varsigma_k)_i$ in the Damour–Navier–Stokes equation and recovers $A_2 = 0$ identically. At $\epsilon = 1/1000$ ($D = 4$, $x = 2$, $Y = P_2$), 128-bit ball arithmetic certifies nonlinear sub- and supersolutions and bounds every $C^2$ cut with $\theta_{\tilde\ell} \ge 0$ strictly below $4\pi r_h^2$ ($A/\pi r_h^2 < 199997/50000$ for $\kappa = 0$, and $< 7999999/2000000$ for $\kappa = 1$).
3. **Branch asymmetry and zero-shear-jump counterexample (Propositions 6.1–6.2).** On outgoing lightcone cuts $\widetilde{\Sigma}_\epsilon = \{u = -r_*(r_0),\, r = r_0(1 + \epsilon Y)\}$ ($D \ge 4$, $\Lambda \le 0$), $N_{-k}$ gives $\Omega_n r_h^n$ identically while $N_{+\ell}$ gives $4 A_{2,\ell} < 0$ at $O(\epsilon^2)$. On the off-center totally umbilic sphere $\Sigma_a = \{|y - a e_z| = r_h\}$ in $D = 4$ isotropic Schwarzschild ($\varsigma_k[\Sigma_a] = \varsigma_\ell[\Sigma_a] \equiv 0$), $A(X_{\mathrm{BNR}}) = 4\pi r_h^2 - \frac{6438933\pi}{8028160} r_h^2 (a/r_h)^4 + O(a^6) < 4\pi r_h^2$ for small $a \neq 0$.
4. **Conformal-curvature omission and printed $D = 4$ BNR formula (Theorem 2.2, Proposition 7.1).** We derive the exact marginal-cut PDE in Gaussian null coordinates, note the omitted conformal-transformation derivative terms in [1, Eqs. (22), (24)] (checked in arXiv:1812.06987v1, the sole arXiv version; published journal PDF not separately opened), and prove that the literal uncorrected $D = 4$ formula [1, Eqs. (38)–(39)] fails on the normal lightcone cut $r(z) = (2 + z^2/4) r_h$ and also gives $A_{\mathrm{pr}} < 4\pi r_h^2$ on $\Sigma_\epsilon$ for all sufficiently large $\ell$ and explicitly at $(\ell, x, \kappa) = (2, 2, 0)$, $(4, 3, 1)$, and $(6, 2, 1)$ (while giving a spurious positive $O(\epsilon^2)$ shift at $(1, 2, 0)$).
5. **Partial results on Q1 (Proposition 8.1).** For $4 \le D \le 8$ and $\Lambda = 0$, attainment holds for nonspherical strictly convex spheres (with strictly positive principal curvatures) in Minkowski space within smooth-homology-slice DEC completions ($S^{\mathrm{(outer)}} = 0$, via [9]) and for $\Sigma_\epsilon$ within smooth time-symmetric ($K = 0$) asymptotically flat completions ($S^{\mathrm{(outer)}} = \Omega_n r_h^n / (4G\hbar)$, via [8]). General Q1, $D = 3$, $\Lambda > 0$, and global nonlinear Cauchy development of BNR characteristic data remain open (see `proof.md`, Section 8.2). No spacetime Penrose inequality is invoked.

## Method

We integrate the exact shear-free vacuum Einstein null constraints in the canonical gauge $\hat\theta_k[\Sigma] = n$ (avoiding non-constant conformal factors), transform to an arbitrary cut $s = S(p)$, prove existence/smoothness via the Banach-space implicit function theorem and Schauder bootstrap, global maximality via the maximum principle, strict outer-minimality and piecewise-null minimality via calibration, EW continuation via Lax–Milgram, and uniqueness of the Schwarzschild–Tangherlini(–AdS) HRT surface via a Kruskal–Szekeres maximum principle. Subtracting the exact outgoing-lightcone identity $\mathcal{F}_{\mathrm{lc}}[r_h/r] \equiv 0$ yields $A_{2,\ell}$ in closed form, whose strict negativity follows from a binomial sum-of-squares expansion in $d = x - 1 > 0$.

## Files

- `proof.md` — Complete, self-contained proof and references.
- `verify.py` — Standalone offline verifier (10 check suites; exact rational/symbolic algebra in `sympy` and `python-flint` plus certified `arb` ball arithmetic; zero floating-point literals, zero `assert` statements).
- `check_output.txt` — Exact stdout of `verify.py` (our own verifier, not an official problem checker), verified byte-identical across `-I -B`, `-I -B -O`, and `-W error -I -B` in a clean directory.
- `log.md` — Timestamped work log (UTC), prior-art search record, and verification history.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Tested environment: Python `3.13.18` (syntax compatible with Python `>= 3.10`), `sympy` `1.14.0`, `python-flint` `0.9.0`. No network access or external data files are required. From a directory containing `verify.py`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (also under `python -I -B -O verify.py` and `python -W error -I -B verify.py`).

## Sources

1. R. Bousso, Y. Nomura, and G. N. Remmen, Phys. Rev. D 99, 046002 (2019), https://arxiv.org/abs/1812.06987, DOI: 10.1103/PhysRevD.99.046002.
2. J. Wang, Phys. Rev. D 102, 066009 (2020), https://arxiv.org/abs/2007.00030, DOI: 10.1103/PhysRevD.102.066009.
3. Y. Nomura and G. N. Remmen, J. High Energy Phys. 2018 (08), 063 (2018), https://arxiv.org/abs/1805.09339, DOI: 10.1007/JHEP08(2018)063.
4. N. Engelhardt and A. C. Wall, J. High Energy Phys. 2019 (05), 160 (2019), https://arxiv.org/abs/1806.01281, DOI: 10.1007/JHEP05(2019)160.
5. S. McCormick, Ann. Global Anal. Geom. 65 (4), 26 (2024), https://arxiv.org/abs/2311.16924, DOI: 10.1007/s10455-024-09956-x.
6. R. M. Soni and A. C. Wall, preprint (2024), https://arxiv.org/abs/2407.16769.
7. A. Ellithy, V. Kakkat, and S. McCormick, preprint (2026), https://arxiv.org/abs/2611.33076.
8. H. L. Bray and D. A. Lee, Duke Math. J. 148 (1), 81–106 (2009), https://arxiv.org/abs/0705.1128, DOI: 10.1215/00127094-2009-020.
9. D. A. Lee, M. Lesourd, and R. Unger, Commun. Math. Phys. 395 (2), 643–677 (2022), https://arxiv.org/abs/2112.12017, DOI: 10.1007/s00220-022-04439-1.
10. H. L. Bray, J. Differential Geom. 59 (2), 177–267 (2001), https://arxiv.org/abs/math/9911173, DOI: 10.4310/jdg/1090349428 (abstract inspected).
11. A. C. Wall, Class. Quantum Grav. 31 (22), 225007 (2014), https://arxiv.org/abs/1211.3494, DOI: 10.1088/0264-9381/31/22/225007 (abstract inspected).
