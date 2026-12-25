# PC-8125: Global integrability and rotation symmetry of nice wire billiards

- **Problem:** PC-8125 (`PC-008125`), *Global integrability and rotation symmetry of nice wire billiards*
- **Page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-8125
- **Claim:** `partial result`
- **Official checker:** none (`verification: expert`)

## Summary of results

PC-8125 asks whether every smooth ($C^\infty$) nice wire $\gamma \subset \mathbb{R}^n$ ($n \ge 2$) whose entire open cylinder $\mathcal{C}$ of directed chords is foliated by essential invariant circles (each winding once around $\mathcal{C}$) of the wire billiard map $T$ must be a closed orbit $\{x_0 + \exp(tA)v : t \in \mathbb{R}\}$ of a one-parameter subgroup of $\mathrm{SO}(n)$. The full conjecture remains open. All proofs in `proof.md` are self-contained and use no unrefereed preprints or unopened papers as premises.

- **Theorem 1.1 (Wojtkowski–Hopf inequality and effective bounds, all $n \ge 2$).** For every smooth nice wire $\gamma \subset \mathbb{R}^n$ of length $L$ and every $T$-invariant Borel set $\mathcal{M} \subset \mathcal{C}$ ($T(\mathcal{M}) = \mathcal{M}$) of locally maximizing orbits, $Q > 0$ on $\mathcal{M}$ and $\int_{\mathcal{M}} (4\sin^2\alpha / Q)\, d\mu \le \int_{\mathcal{M}} (2r / (1 + \cos\psi))\, d\mu \le M(\gamma)$, with pointwise equality on every nice closed $\mathrm{SO}(n)$ one-parameter orbit. Without dynamical hypotheses, $M(\gamma) = C(\gamma) - P(\gamma) \le L^2/2$, with equality if and only if $\gamma$ is a planar circle. When every orbit in $\mathcal{C}$ is locally maximizing (in particular, when $\gamma$ is totally integrable), $\pi^2 L^2 / (2 I(\gamma)) \le \Lambda(\gamma) \le M(\gamma) \le L^2/2$, so $2 I(\gamma) M(\gamma) \ge \pi^2 L^2$ and $I(\gamma) \ge \pi^2$ (equality iff planar circle), together with $\pi \int_0^L \kappa^{-1}\, dx \le M(\gamma)$ and a Fenchel-excess bound. Part (d) gives two explicit lower bounds on $\mu(\mathcal{C} \setminus \mathcal{M})$.
- **Theorem 1.2 (Planar and round $2$-sphere identity and rigidity, all $n \ge 2$).** For every $C^2$ embedded closed curve (not assumed nice or convex) in an affine $2$-plane or a round $2$-sphere $S^2(x_0, R) \subset \mathbb{R}^n$ ($n \ge 3$, $R > 0$), $I(\gamma) = \pi^2$ (on $S^2(0, 1)$, $\langle V(x), \nu(x)\rangle = (2\pi - A)/4$ and $\int_0^L \langle V(x), -\gamma(x)\rangle\, dx = \pi A - A^2/4$). Consequently, every smooth nice wire in an affine $2$-plane (recovering Bialy's 1993 theorem) or a round $2$-sphere whose orbits are all locally maximizing is a planar circle (for the Euclidean-chord wire billiard, with no hemisphere restriction). Every non-circular smooth nice wire $\gamma_0$ in an affine $2$-plane or a round $2$-sphere (of length $L$, maximum curvature $\kappa_{\max}$) satisfies $\mu(\mathcal{C} \setminus \mathcal{M}) \ge \pi^2(L^2 - 2M(\gamma_0))/(4\pi L + 2\kappa_{\max} M(\gamma_0)) > 0$ for every $T$-invariant Borel set $\mathcal{M} \subset \mathcal{C}$ ($T(\mathcal{M}) = \mathcal{M}$) of locally maximizing orbits, and has a $C^2$-open neighborhood in $C^\infty(\mathbb{R}/2\pi\mathbb{Z}, \mathbb{R}^n)$ containing no smooth nice wire with all orbits locally maximizing.
- **Theorem 1.3 and Corollary 1.4 ($C^2$-local rigidity and deficit gap in $\mathbb{R}^3$).** There exists a constant $\delta_0 > 0$ (not computed explicitly) such that every smooth nice wire $\gamma \in C^\infty(\mathbb{R}/2\pi\mathbb{Z}, \mathbb{R}^3)$ with $\|\gamma - \gamma_0\|_{C^2} \le \delta_0$ ($\gamma_0(t) = (\cos t, \sin t, 0)$) and all orbits locally maximizing is a planar circle. Combined with Theorem 1.2(b), this gives a $C^2$-open neighborhood of all planar and spherical smooth nice wires in $\mathbb{R}^3$ with the same rigidity. For a smooth nice wire in $\mathbb{R}^3$ of length $L$ with all orbits locally maximizing and $L^2 \|\gamma_{sss}\|_{L^\infty} \le K$ ($K > 0$), there exists $\delta(K) > 0$ such that any of $M(\gamma) \ge (L^2/2)(1 - \delta)$, $I(\gamma) \le \pi^2 + \delta$, or $\int_0^L \kappa\, ds \le 2\pi + \delta$ forces a planar circle.
- **Theorem 1.5 (Cylinders and $\mathbb{R}^3$ symmetries, totally integrable).** (a) For $n \ge 2$ and any closed $\mathrm{SO}(n)$ one-parameter orbit $C_0 \subset \mathbb{R}^n$ (not assumed nice), every essential smooth totally integrable nice wire in $C_0 \times \mathbb{R} \subset \mathbb{R}^{n+1}$ is $C_0 \times \{z_0\}$. (b) Every smooth totally integrable nice wire $\gamma \subset \mathbb{R}^3$ with $\operatorname{Sym}^+(\gamma) \neq \{\mathrm{id}\}$ (any nontrivial Euclidean isometry preserving the orientation of $\gamma$, regardless of ambient orientation) is a planar circle—including centrally symmetric wires, wires with a symmetry of order at least $3$, and wires with $|\operatorname{Sym}(\gamma)| \ge 3$.
- **Theorem 1.6 (Clifford tori and cyclic symmetries in $\mathbb{R}^4$, totally integrable).** On $\mathbb{T}_{a,b} = \{(a e^{i\theta_1}, b e^{i\theta_2})\} \subset \mathbb{C}^2 = \mathbb{R}^4$ ($a, b > 0$): (a) every smooth totally integrable nice wire of homology class $(p_1, p_2)$ with $p_1 + p_2$ odd is a closed $\mathrm{SO}(4)$ one-parameter orbit; (b) when $p_1, p_2$ are both odd, $\gamma(s + L/2) = -\gamma(s)$, and if in addition $\gamma$ is a smooth graph $\{(a e^{it}, b e^{i(mt + \psi(t))})\}$ ($m$ odd) with $\psi$ $(2\pi/k_0)$-periodic for some integer $k_0 \ge 3$, then $\psi$ is constant; (c) an ambient smooth totally integrable nice wire in $\mathbb{R}^4$ satisfying $\gamma(s + L/k) - x_0 = g(\gamma(s) - x_0)$ for even $k \ge 4$ and $g \in \mathrm{SO}(4)$ orthogonally conjugate to $\operatorname{diag}(R_{2\pi m_1/k}, R_{2\pi m_2/k})$ with $m_1$ odd, $m_2$ even, and $m_2 \not\equiv 0 \pmod k$ is a closed $\mathrm{SO}(4)$ one-parameter orbit.
- **Theorem 1.7 (Deformations of $(a e^{it}, b e^{imt})$ in $\mathbb{R}^4$, $m \ge 2$, $a, b > 0$).** For $m = 2$, $\gamma_0(t) = (a e^{it}, b e^{2it})$ is nice if and only if $0 < b < a/2$. For any nice $\gamma_0$: (a) for every smooth $2\pi$-periodic $\psi$, $\gamma_\varepsilon(t) = (a e^{it}, b e^{i(mt + \varepsilon\psi(t))})$ admits a smooth foliation of the open cylinder invariant to first order in $\varepsilon$ (not in general exact for $\varepsilon \neq 0$; uniform reflection residual $\le C_* \varepsilon^2 \sin^2(d/2)$ and map defect $\le C_* \varepsilon^2 \sin(d/2)$), not tangent to any smooth family of closed $\mathrm{SO}(4)$ one-parameter orbits whenever $\psi$ is non-constant; (b) exact classification of all smooth ambient $\mathbb{R}^4$ deformations whose first-order periodic-action variations $M_{p,q}^{(1)}(t)$ are constant for all $q \ge 2$, $1 \le p < q$; (c) in the gauge with first polar angle $t$, if $M_{p,q}^{(1)}$ and $M_{p,q}^{(2)}$ are constant (in particular, if $\gamma_{\varepsilon_j}$ is nice and totally integrable along $\varepsilon_j \to 0$, $\varepsilon_j \neq 0$) and $\psi_1$ is a trigonometric polynomial, then $\deg \psi_1 \le m + 1$, and for $m = 2$ with $u_1 = v_1 = 0$, $\deg \psi_1 \le 2$ (via $2 K(\pi/3) r_0(\pi/3) + K(\pi) r_0(\pi) = 27 a^2 s^2 / ((1 - 4s)(36 s^2 + 14 s + 1)) > 0$ for $s = b^2/a^2 \in (0, 1/4)$).
- **Proposition 1.8 (Failure of the unweighted arc-length Hopf integral, $n \ge 3$).** The unweighted integral satisfies $H_1(\gamma) = \frac{1}{4}\iint_{\mathcal{C}} (r_{uw}^2 - r_{uu}^2)\, dx\, dy$, and for $\gamma_\varepsilon(t) = ((1 + 8\varepsilon^2 \cos 16t)\cos t, (1 + 8\varepsilon^2 \cos 16t)\sin t, \varepsilon \cos 8t)$ (with zero extra coordinates for $n > 3$), $\lim_{\varepsilon \to 0} \varepsilon^{-4} H_1(\gamma_\varepsilon) = 4224\pi^2 > 0$, so $H_1(\gamma_\varepsilon) > 0$ on non-integrable smooth nice wires for all sufficiently small $\varepsilon > 0$.

## What remains open

- Unrestricted global $n = 3$ nice wires outside the $C^2$-neighborhood of planar and spherical nice wires, not essential on a round cylinder, and with $\operatorname{Sym}^+(\gamma) = \{\mathrm{id}\}$ (trivial symmetry group, or generated by a single curve-orientation-reversing plane reflection or half-turn).
- Explicit numerical values for $\delta_0$ and $\delta(K)$, and removing the $L^2 \|\gamma_{sss}\|_{L^\infty} \le K$ assumption in Corollary 1.4.
- General $n \ge 4$ (global and local rigidity), contractible curves on $C_0 \times \mathbb{R}$ and $\mathbb{T}_{a,b}$, essential curves on $\mathbb{T}_{a,b}$ with $p_1, p_2$ both odd outside the stated graph and $k_0 \ge 3$ periodicity class, and $\mathbb{R}^4$ cyclic symmetries outside Theorem 1.6(c).
- In Theorem 1.7(c), non-polynomial smooth $\psi_1$, low-degree modes ($\deg \psi_1 \le m + 1$, or $\deg \psi_1 \le 2$ for $m = 2$, $u_1 = v_1 = 0$), deformations into $\mathbb{R}^n$ ($n \ge 5$), and general $(p_1, p_2)$ orbits.

## Method overview

1. **Twist-map foundations and $\mathrm{SO}(n)$ characterization (Section 2):** Fourier-orthogonality characterization of closed $\mathrm{SO}(n)$ one-parameter orbits (Proposition 2.1), plus self-contained proofs of the Birkhoff graph theorem (Lemma 2.2), continuous-graph calibration and strict positive definiteness of $H_N$ (Lemma 2.3), and uniqueness/full periodicity of rational leaves (Lemma 2.4).
2. **Rescaled Hopf inequality (Section 3):** A finite-step Schur-complement recursion on the $\sin\alpha$-rescaled Hessian yields uniformly bounded Riccati quantities up to $\alpha \in \{0, \pi\}$, combined with $\iint \langle T_1, T_2\rangle\, dx\, dy = 0$ and Cauchy–Schwarz.
3. **Spherical identity and $C^2$-local rigidity (Sections 4–5):** Stokes' theorem on $S^2$, $\Delta_{S^2} \ln|q - y| = -1/2$, and Gauss–Bonnet give $I(\gamma) = \pi^2$. Near the unit circle in $\mathbb{R}^3$, a six-parameter similarity gauge, $H^2$-coercivity of $D_h^2 G$, exact vanishing of $D_z^2 D_h G(0, 0)$ (via the kernel $-2 k^2(k^2 - 1)\sin w \cos(kw)$), a fourth-order $C^2$ remainder estimate, and the area-vector bound $P(\gamma) \ge L^{-7}\int_0^L |\langle \gamma', J\rangle|^4\, ds$ force $M(\gamma) < \Lambda(\gamma)$ for every non-circular perturbation.
4. **Symmetry, Clifford tori, and $\mathbb{R}^4$ deformations (Sections 6–7):** Discrete cosine orthogonality on $(p, k)$-periodic orbits, dyadic period-doubling on rational leaves using the exact Hessian determinant $F^4 \det D^2 F$ on $\mathbb{T}_{a,b}$, and first-/second-order periodic-action expansions via the implicit function theorem and Schur complement $K(d) = \det D^2 F / r_0''$.

## Files in this package

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete self-contained proof, including the 20-statement (23-row) prior-art comparison table in Section 1.4.
- `verify.py` — standalone offline exact verifier (Python standard-library `fractions` and `sympy` only; no floating-point arithmetic, file I/O, or network access).
- `check_output.txt` — exact captured stdout of `verify.py` (826 exact checks: 825 across six groups plus 1 consistency check).
- `log.md` — UTC-timestamped work log covering literature checks, attempts, dead ends, and verification.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders and unchecked consent boxes).

## Sources

Directly opened primary sources (arXiv PDFs inspected; Crossref `filter=updates:` returned 0 and OpenAlex `is_retracted: false`):

1. M. Bialy, A. E. Mironov, and S. Tabachnikov, *Wire billiards, the first steps*, Adv. Math. 368 (2020), 107154, DOI `10.1016/j.aim.2020.107154`, `arXiv:1905.13617v1`, https://arxiv.org/abs/1905.13617.
2. V. Dragović and A. E. Mironov, *On Differential Equations of Integrable Billiard Tables*, Acta Math. Sin. (Engl. Ser.) 40 (2024), no. 1, 417–424, DOI `10.1007/s10114-024-2450-5`, `arXiv:2207.09585v1`, https://arxiv.org/abs/2207.09585.
3. M. Bialy and A. E. Mironov, *Integrable Billiards and Related Topics*, Proc. ICM 2026, Vol. 5, pp. 42–58, DOI `10.1137/25m1804078`, `arXiv:2510.03790v2`, https://arxiv.org/abs/2510.03790.

Classical references cited solely for context and comparison (full text not directly opened; not used as premises; full metadata in `proof.md` References `[4]–[9]`): Bialy (1993, `10.1007/BF02572397`), Wojtkowski (1994, `10.4310/jdg/1214455290`), Bialy (2015, `10.4171/cmh/349`), Bialy (2013, `10.3934/dcds.2013.33.3903`), Pohl (1968, `10.2307/2373302`), and Banchoff–Pohl (1971, `10.4310/jdg/1214430403`).

## Reproduction

Requires Python 3.13 (tested with 3.13.18) and SymPy (tested with 1.14.0, with mpmath 1.3.0). From the directory containing `verify.py` (or any clean working directory passing the path to `verify.py`), run:

```bash
env -i PATH=/usr/bin:/bin \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONHASHSEED=11 \
  python3 -W error -I -B verify.py
```

(If `python3` is installed in a virtual environment outside `/usr/bin:/bin`, invoke that interpreter directly.) Runtime is roughly 40–50 seconds on a single CPU core, and stdout matches `check_output.txt` byte-for-byte, ending with:

```text
ALL PASS: 826 exact checks verified (825 group checks + 1 consistency check)
```
