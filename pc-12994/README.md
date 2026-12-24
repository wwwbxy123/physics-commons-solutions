# PC-12994: Smooth Five-Dimensional Supersymmetric Black Holes with a Single Nontriholomorphic Axial Symmetry

**Problem:** PC-12994 — https://openrsi.foundation/openrsi-physics/#commons/p/PC-12994

**Claim:** `full solution` (affirmative: rigorous construction)

**Checker verdict:** no checking program for this problem

## Summary of Result

We answer PC-12994 in the affirmative. For every sufficiently small nonzero real parameter $b$ ($0 < |b| < b_*$), we prove the existence of a connected, simply connected, spin, five-dimensional real-analytic (in particular $C^\infty$) asymptotically flat supersymmetric black hole spacetime $(\mathcal{M}_b, g_b, F_b, \epsilon_b)$ of ungauged minimal supergravity such that:

- $V$ (the bilinear of the globally defined Killing spinor $\epsilon_b$) is complete, stationary, and asymptotically $\partial_{u^0}$, with $\partial^m(g_b - \eta) = O(R^{-2-m})$, $\partial^m g_{b,0I} = O(R^{-3-m})$, $\partial^m F_b = O(R^{-3-m})$ for all $m \ge 0$, and positive ADM mass ($g_{b,00} = -1 + 2\mu_b R^{-2} + O(R^{-4})$, $\mu_b \to 100$ as $b \to 0$).
- The domain of outer communications $\langle\!\langle \mathcal{M}_b \rangle\!\rangle \cong \mathbb{R}_t \times \Sigma_b$ is globally hyperbolic ($-g_b^{tt} \ge 1/2$ everywhere), with Cauchy slices having one asymptotically flat end and one asymptotically cylindrical end $\mathbb{R} \times L(3,1)$.
- $(g_b, F_b, \epsilon_b)$ extend real-analytically across the degenerate future event horizon $\mathcal{H}^+$ (and a disjoint past horizon $\mathcal{H}^-$), whose compact spacelike cross-section is $L(3,1) = S^3/\mathbb{Z}_3$ with static near-horizon geometry $\mathrm{AdS}_2 \times L(3,1)$.
- $W$ is a complete axial Killing field (generic period $4\pi$) satisfying $\mathcal{L}_W F_b = 0$ and $[V, W] = 0$, and $\operatorname{span}(V, W)$ contains a timelike direction at every point of $\langle\!\langle \mathcal{M}_b \rangle\!\rangle$.
- $W$ rotates the hyper-Kähler triple ($\mathcal{L}_W X^{(1)} = -X^{(2)}$, $\mathcal{L}_W X^{(2)} = X^{(1)}$, $\mathcal{L}_W X^{(3)} = 0$), so $\mathcal{L}_W \epsilon_b \neq 0$. The full Killing algebra of $(\langle\!\langle \mathcal{M}_b \rangle\!\rangle, g_b)$ is $\operatorname{span}_{\mathbb{R}}(V, W)$, so $W$ is unique up to rescaling and no axial isometry preserves all three complex structures.

## Method

1. **Seed:** Symmetric collinear three-center $(-1, 3, -1)$ ambipolar Gibbons–Hawking $L(3,1)$ black lens ($a = 1$, $k_1 = k_2 = 2$, $k_0 = m_0 = 0$, $\ell_0 = 1$) with $W = \partial_\phi$. A static near-horizon geometry avoids the logarithmic angular shift in $\psi$; $D = |3\hat e_0 - \hat e_1 - \hat e_2|^2 \ge 1$ ensures $\operatorname{span}(V, W)$ is timelike; and an elementary prolate-spheroidal inequality proves $-g_0^{tt} > 1$ globally.
2. **Deformed base:** An $SL(2, \mathbb{C})$ boost $S_b = \bigl(\begin{smallmatrix}\cosh b & \sinh b \\ \sinh b & \cosh b\end{smallmatrix}\bigr)$ of the asymptotic flat Kähler potential, paired with the center-shift modulus $(a_1, a_2) = (1 + \varepsilon, -1 + \varepsilon)$, is solved via an overlapping Schwarz–Legendre implicit function theorem coupling the integrated $SU(\infty)$ Toda equation to the complex Monge–Ampère equation (using the Kelvin transform at infinity and Fenchel–Young + strong maximum principle for overlap uniqueness).
3. **Log-free Green's function:** A self-contained Plebański Lax pair + Bochner–Martinelli + Penrose-transform integral proves that the local fundamental solution and its first $\varepsilon$-variation on a real-analytic hyper-Kähler $4$-ball have no logarithmic singularity; $\exp(2\pi W) = -I$ eliminates odd powers of geodesic distance.
4. **BPS hierarchy and bubble equation:** All three BPS layers come from the third-order $\varepsilon$-jet of the deformed base plus the global Green's function and its first $\varepsilon$-variation. Integrating $\partial_z M_0$ from $z = +\infty$ and using the involution $\sigma: (x, y) \mapsto (-x, -y)$ leaves one affine-linear bubble equation $c_1(\ell_0, b) = 0$ with $\partial_{\ell_0} c_1(\ell_0, 0) = -3$.
5. **Horizon, spinor, and symmetry:** Cancellation of the $\tilde z^{-1}$ pole of $d\hat\omega$ and Ricci-flatness give real-analytic Eddington–Finkelstein extensions across $\varrho = 0$. The flat rank-$2$ subbundle $E = \ker(V^\alpha \gamma_\alpha - f)$ gives a global Killing spinor on simply connected spin $\mathcal{M}_b$. Killing transport, the $2W$-weights $(+1, -3)$ at the fixed point $\mathbf{a}_1$, and the non-antipodal asymptotic positions $w_1' = \tanh b, w_2' = \coth b$ of the two $\mathbb{Z}_3$ arcs force $\mathfrak{iso}(\langle\!\langle \mathcal{M}_b \rangle\!\rangle, g_b) = \operatorname{span}_{\mathbb{R}}(V, W)$.

## Package Contents

- `proof.md` — Complete, self-contained proof (Sections 1–8 and References).
- `verify.py` — Standalone, offline, exact symbolic and rational verification script (Python standard library + SymPy; zero user-level floating-point operations, zero `assert` statements).
- `check_output.txt` — Exact output of `verify.py` (reproduced identically across isolated and optimized runs with distinct hash seeds).
- `log.md` — Chronological UTC work log covering prior-art checks, abandoned attempts, and verification.
- `issue_draft.md` — Draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.11+ (for the `-P` flag below; `verify.py` itself uses Python 3.10+ syntax) and SymPy (tested with Python 3.13.18 and SymPy 1.14.0; no network access, no external data files):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

(If SymPy is installed in a virtual environment, invoke that environment's `python` binary.)

## Sources Used

All cited physics papers were inspected from their arXiv TeX sources (not publisher PDFs); full bibliographic details appear in `proof.md`:

- D. Katona and J. Lucietti, *Commun. Math. Phys.* 399 (2023) 1151–1201, https://arxiv.org/abs/2206.11782
- H. S. Reall, *Phys. Rev. D* 68 (2003) 024024 (Erratum: *Phys. Rev. D* 70 (2004) 089902), https://arxiv.org/abs/hep-th/0211290
- J. P. Gauntlett, J. B. Gutowski, C. M. Hull, S. Pakis, and H. S. Reall, *Class. Quant. Grav.* 20 (2003) 4587–4634, https://arxiv.org/abs/hep-th/0209114
- H. K. Kunduri and J. Lucietti, *Phys. Rev. Lett.* 113 (2014) 211101, https://arxiv.org/abs/1408.6083
- V. Breunhölder and J. Lucietti, *Commun. Math. Phys.* 365 (2019) 471–513, https://arxiv.org/abs/1712.07092
- B. E. Niehoff and H. S. Reall, *JHEP* 04 (2016) 130, https://arxiv.org/abs/1601.01898
- I. Bena, N. Bobev, and N. P. Warner, *JHEP* 08 (2007) 004, https://arxiv.org/abs/0705.3641
- A. Tyukov, R. Walker, and N. P. Warner, *Class. Quant. Grav.* 36 (2019) 015021, https://arxiv.org/abs/1807.06596
