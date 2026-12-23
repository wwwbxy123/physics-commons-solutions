# PC-15534: Uniqueness of Smooth Force-Free Equilibria at Fixed Line-Tied Magnetic Topology

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-15534
Classification: `partial result` (no official checking program; `verification: expert`).

## Summary of Results

This package gives a complete, self-contained, non-computer-assisted proof of three results for the full three-dimensional zero-pressure nonlinear force-free system $\nabla \cdot B = 0$, $(\nabla \times B) \times B = 0$ (equivalently $\nabla \times B = \alpha B$ with $B \cdot \nabla \alpha = 0$ when $|B| > 0$):

1. **Theorem 1.1 (Full-3D non-uniqueness).** Let $\Omega = (0, \pi) \times (0, 2\pi)$ (bounded, convex, star-shaped), $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z}) \times (\mathbb{R}/4\pi\mathbb{Z})$, $\lambda = 17/4$, $\psi_0(x_1, x_2) = \sin(2x_1)\sin(x_2/2)$, and $B_0 = (\varepsilon \partial_2 \psi_0, -\varepsilon \partial_1 \psi_0, \sqrt{1 + \lambda \varepsilon^2 \psi_0^2})$, with $\alpha_0 = \varepsilon \lambda \psi_0 / B_{0,z}$. There exists $\varepsilon_0 \in (0, 1/8]$ such that for every $\varepsilon \in (0, \varepsilon_0]$, there exist $T_c(\varepsilon) \in (1/16, 8)$ and a sequence $(T_n, B_{1,n})_{n \ge 1}$ with $T_n \in (1/16, 8)$, $T_n \to T_c(\varepsilon)$, $L_n = T_n / \varepsilon$, and $B_{1,n} \in C^\infty(\mathbb{T}^2 \times [0, L_n]; \mathbb{R}^3)$ such that $B_{1,n}$ is a smooth nonlinear force-free equilibrium distinct from $B_0$ on $V_n = \Omega \times (0, L_n)$, strictly $z$-dependent, with nonconstant $\alpha_{1,n}$, $B_{1,n,z} \ge 1/2 > 0$ (no null points, bald patches, closed field lines, or separatrix surfaces), $\|B_{1,n} - B_0\|_{C^1} \to 0$, identical $B \cdot n$ on all six faces of $\partial V_n$, and identical footpoint map $F_{1,n} = F_0$. An explicit $C^\infty$ compressible ideal-MHD isotopy $\phi_t$ carries $B_0$ to $B_{1,n}$ with $v_t = 0$ on $z = 0, L_n$ and on all four vertical edges, and $v_t \cdot n = 0$, $v_{t,3} = 0$, $n \times (v_t \times B_t) = 0$ on every open face of $\partial V_n$ (preserving all pairwise winding angles, field-line helicity, and relative helicity). On the compact doubly periodic slab $\mathbb{T}^2 \times (0, L_n)$ and the infinite Parker slab $\mathbb{R}^2 \times (0, L_n)$, $v_t = 0$ holds on the entire boundary $\partial V = \{z = 0, L_n\}$. Moreover, $B_0$ is obtained from the uniform axial field $\bar B e_z$ by an explicit $C^\infty$ ideal-MHD isotopy with $v \cdot n = 0$ on $\partial V_n$, and has linearized rotation phase $T_n (1 + \lambda \varepsilon^2)^{-1/2} > 1/17$ at $(\pi/4, \pi)$.
2. **Theorem 1.2 (Axisymmetric positivity, strict energy minimality, and global uniqueness).** On any straight circular cylinder $V_{\mathrm{cyl}} = D_R \times (0, L)$ ($R, L > 0$), every smooth axisymmetric force-free equilibrium $B_1$ with $B_1 \cdot n = 0$ on $r = R$, $B_{1,z} > 0$ on $z = 0, L$, $|B_1| > 0$, and all field lines passing from $z = 0$ to $z = L$ satisfies $B_{1,z} > 0$ everywhere on $\overline{V_{\mathrm{cyl}}}$, strictly minimizes magnetic energy among all admissible axisymmetric divergence-free fields with the same $B \cdot n$ and twist profile $\Phi(s)$, and is therefore unique among smooth axisymmetric force-free equilibria in its class (including under any, possibly non-axisymmetric, smooth 3D ideal-MHD isotopy with $v_t = 0$ on $z = 0, L$ and $v_t \cdot n = 0$ on $r = R$).
3. **Proposition 1.3 (Literal no-slip lateral-wall constraint and corner compatibility).** On a smooth lateral boundary face $\Gamma = \gamma \times (0, L)$ with $B_1 \cdot n = 0$, a $C^1$ isotopy fixing $\Gamma$ pointwise forces $B_2 = \mu B_1$ with $\mu = (\det D\phi_1)^{-1} > 0$ ($\mu = 1$ on $\overline{\gamma} \times \{0, L\}$ if the end plates are fixed; $B_2 = B_1$ if incompressible), and $B_{1,z}\partial_s \mu - B_{1,\tau}\partial_z \mu = 0$ for force-free fields with $|B_1| > 0$. Moreover, any $C^1$ force-free field with $B \cdot n = 0$ on $\Gamma$ obeys $\alpha B_\tau = -\partial_n(B_z|_{z=0,L})$ along $\gamma \times \{0, L\}$.

## Scope and Open Parts

We classify the claim conservatively as `partial result` because on the bounded Euclidean box $V_n \subset \mathbb{R}^3$, Theorem 1.1 permits tangential slip on $\Gamma_{\mathrm{lat}}$ ($v_t \cdot n = 0$, $n \times (v_t \times B_t) = 0$) rather than enforcing literal no-slip $v_t = 0$ on $\Gamma_{\mathrm{lat}}$. Under the standard conducting-wall line-tied formulation on a bounded convex box (or with literal $v_t = 0$ on $\partial V$ on $\mathbb{T}^2 \times (0, L_n)$ and $\mathbb{R}^2 \times (0, L_n)$), Theorem 1.1 settles uniqueness in the negative. Also left open: incompressible ($\nabla \cdot v_t = 0$) isotopies, non-axisymmetric $C^\infty$ non-uniqueness on $D_R \times (0, L)$, constant end-plate $B_z$, chaotic/non-integrable braids, explicit $\varepsilon_0$, real-analyticity, and the bifurcation direction / energy ordering / stability of $B_{1,n}$.

## Method

- **Theorem 1.1:** Reflection symmetry $G = \{\mathrm{id}, M_1, M_2, M_1 M_2\}$ on $\mathbb{T}^2$ eliminates all corner singularities on $\overline{V_n}$. A forced rescaled 3D Lagrangian system (coupling the field-line flow, pullback div-curl, and anisotropic 3D elliptic equation for $B_z = 1 + \varepsilon^2 w$) is solved in $\varepsilon$-weighted Sobolev spaces via a Volterra contraction and the implicit function theorem. The footpoint constraint reduces to $\Phi = \mathrm{curl}_\perp(F_0^{-1} \circ X(\cdot, 1) - \mathrm{id}) = 0$, whose linearization is invertible plus compact (Fredholm of index $0$). The second variation $Q_T$ is coercive plus compact, satisfies $\mu_1(1/16) > 1 - 289/1536 > 1/2$, and satisfies $\mu_1(8) < 0$ via the exact 3D trial-function formula $-29/1024 + 5\pi^2/(32 T^2) + 221\pi^2 \varepsilon^2/(1024 T^2)$ (for $f = \sin x_1 \sin(x_2/2)$). A unified low-regularity estimate gives $\mu_1(T) < 0$ for all $T \in (T_c, 8]$ and $\ker Q_T \subset C^\infty$. Variational Lyapunov–Schmidt reduction plus an elementary finite-dimensional bifurcation lemma produces distinct unforced solutions without assuming $\dim \ker Q_{T_c} = 1$ or computing a quartic coefficient. An Alinhac good-unknown difference-quotient bootstrap (with a $k$-independent $\varepsilon_0$) followed by $Z$-induction upgrades every solution to $C^\infty$.
- **Theorem 1.2:** Azimuthal $H^2$ monotone iteration and the sliding method for $-\Delta^* \psi_1 = I_1(\psi_1) I_1'(\psi_1)$ prove $B_{1,z} > 0$ on $\overline{V_{\mathrm{cyl}}}$, and an exact 3D calibration identity combined with pointwise completion of the square in $B_\phi$ and the poloidal flow map ($r\,dr\,dz = ds\,d\tau$) gives strict energy minimality and uniqueness.

## Files

- `proof.md` — complete, self-contained proofs of Theorem 1.1, Theorem 1.2, and Proposition 1.3, plus references.
- `verify.py` — standalone offline exact symbolic and rational verification script (Python standard library `fractions`, `sys` plus `sympy`; zero floats, zero `assert` statements, all checks via `require()` raising `RuntimeError`).
- `check_output.txt` — exact stdout of `verify.py` from a clean-directory replay (byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — UTC-timestamped work log covering prior-art searches, abandoned approaches, exploratory checks, and final verification.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders and unchecked consent boxes).
- `README.md` — this file.

## Reproduction

Requires Python 3.10+ and SymPy (tested with Python 3.13.18 and SymPy 1.14.0; no network or filesystem access):

```bash
python3 -I -B verify.py
python3 -I -B -O verify.py
```

Both commands print the exact contents of `check_output.txt` (`ALL 6 SUITES PASSED (1433 exact checks)`) and exit with code 0.

## Sources Used

None of the proofs rely on any unrefereed preprint or unopened source. Two recent unrefereed Zenodo preprints ([Mae26], [Goe26]) are disclosed for context (public metadata/abstract only inspected; PDFs, archives, and repositories not opened; not used in the proof).

- [Aly05] J. J. Aly (2005), *Astron. Astrophys.* 429(1), 15–18 (metadata/abstract only): https://doi.org/10.1051/0004-6361:20041547
- [Bin72] M. Bineau (1972), *Commun. Pure Appl. Math.* 25(1), 77–84 (metadata only; via [PH20, §4.4.1]): https://doi.org/10.1002/cpa.3160250107
- [Goe26] D. Goel (2026), unrefereed Zenodo preprint v1, 2026-12-22 (concept DOI 10.5281/zenodo.25539582; metadata/abstract only): https://doi.org/10.5281/zenodo.25539583
- [HBZ10] Y.-M. Huang, A. Bhattacharjee, E. G. Zweibel (2010), *Phys. Plasmas* 17(5), 055707, arXiv:1003.5927v1 (full arXiv PDF): https://doi.org/10.1063/1.3398486 | https://arxiv.org/abs/1003.5927
- [Mae26] Y. Maeda (2026), unrefereed Zenodo preprint v3.0, 2026-12-23 (concept DOI 10.5281/zenodo.25171160; metadata/description only): https://doi.org/10.5281/zenodo.25545937
- [NB98] C. S. Ng, A. Bhattacharjee (1998), *Phys. Plasmas* 5(11), 4028–4040 (metadata/abstract only): https://doi.org/10.1063/1.873125
- [NR10] T. Neukirch, Z. Romeou (2010), *Sol. Phys.* 261(1), 87–106, arXiv:0910.5886v1 (full arXiv PDF): https://doi.org/10.1007/s11207-009-9480-0 | https://arxiv.org/abs/0910.5886
- [PH20] D. I. Pontin, G. Hornig (2020), *Living Rev. Sol. Phys.* 17(1), 5 (full published PDF): https://doi.org/10.1007/s41116-020-00026-5
- [YH13] A. R. Yeates, G. Hornig (2013), *Phys. Plasmas* 20(1), 012102, arXiv:1208.2286v2 (full arXiv PDF): https://doi.org/10.1063/1.4773903 | https://arxiv.org/abs/1208.2286
- [YH14] A. R. Yeates, G. Hornig (2014), *J. Phys.: Conf. Ser.* 544, 012002, arXiv:1304.8064v1 (full arXiv PDF): https://doi.org/10.1088/1742-6596/544/1/012002 | https://arxiv.org/abs/1304.8064
