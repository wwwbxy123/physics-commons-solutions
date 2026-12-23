# PC-13657: Non-isolation criteria in $C^k$ and isolated steady Euler stream functions in $C^{k,\alpha}$ on the flat two-torus

- **Problem:** Physics Commons PC-13657 (PC-013657), *Isolated steady Euler stream functions on the two-torus* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-13657
- **Claim:** `partial result` (no milestones; no official checking program; `verification: expert`)

## Summary of results

The full integer-order question—whether a nonconstant steady Euler stream function class in $\mathcal{S}_k = S_k / {\sim}$ (modulo translations, positive scaling, and additive constants) can be isolated in the $C^k(\mathbb{T}^2)$ topology for an integer $k \ge 2$—remains open in general. We prove two complementary sets of results in `proof.md`:

1. **Non-isolation in the exact integer-order $C^k(\mathbb{T}^2)$ quotient** (every flat two-torus $\mathbb{T}^2 = \mathbb{R}^2/\Gamma$ and every integer $k \ge 2$):
   - **Theorem 1:** Unconditional non-isolation for shear flows, flows with a locally flat ball / embedded radial annulus / periodic shear strip, affine vorticity laws, one-sided Lipschitz laws $F(s) - F(t) \ge -\lambda_1(s - t)$, and spectral-gap regimes ($F'(\psi) \ge -\lambda_2$ when $\dim E_{\lambda_1} = 2$; $F'(\psi) \ge -\nu_2$ for odd-odd $\psi - \bar\psi$ on rectangular tori, e.g., $\nu_2 = 5$ on $(\mathbb{R}/2\pi\mathbb{Z})^2$).
   - **Theorem 2:** Semilinear flows $\Delta \psi = F(\psi)$ with arbitrary critical sets (no Morse assumption) and optional finite signed-isometry symmetry $H$, via exact torus-flux band controls whose annihilator in $K^H$ is $T^H + (K^H \cap \ker M)$: (i) first-order observability $U = \{0\}$; (ii) topological/variational persistence allowing arbitrary $U$ (Brouwer degree of the reduced map, Leray–Schauder degree on a translation slice, and $H^1$-local minimizers on the mean-zero $L^2$-sphere); and (iii) second-order quadratic bifurcation and a high-frequency Kapitza/ponderomotive criterion allowing $U \neq \{0\}$ and degree $0$.
   - **Corollary 4.4:** Explicit $s^{-1/2}$ asymptotic of the ponderomotive observation $\rho_{v, B_\pm}(c + s)$ at a simple Morse saddle (with opposite signs on the two opposite hyperbolic sectors), verifying Theorem 2(iii-b)(1) whenever the local Killing-subtracted cubic derivative $\partial_{e_1}^3 \hat v(p)$ is nonzero (or $\partial_{e_2}^3 \hat v(p) \neq 0$ on $\psi < c$).
   - **Theorem 3:** Low-regularity $k = 2$ Morse semilinear flows with merely Hölder (possibly nowhere-differentiable) $F \in C^{0,\alpha}$: a distributional $H^1 \to H^{-1}$ linearization gives smooth inequivalent approximants converging in $C^{2,\gamma}$ for every $\gamma \in (0, \alpha)$ (hence in $C^2$) whenever $K^H \cap \ker M \subset T^H$.
   - **Theorem 4:** Smooth branched (non-semilinear) Morse flows: the piecewise slopes $V, V_2$ extend to $C^\infty(\mathbb{T}^2)$, and matched-jet smoothing with a torus-flux correction gives $C^\infty$ inequivalent approximants in $C^k$ for every $k \ge 2$ under $U = \{0\}$, the ponderomotive condition, or Corollary 4.4.

2. **Sharp topological contrast in $C^{k,\alpha}(\mathbb{T}^2)$** (Theorem 5):
   - On every rectangular flat two-torus $(\mathbb{R}/L_1\mathbb{Z}) \times (\mathbb{R}/L_2\mathbb{Z})$ (including the standard square torus), for every integer $k \ge 2$ and every $\alpha \in (0, 1)$, there exists a nonconstant, mean-zero steady stream function $\psi_* \in S_{k,\alpha}$ such that every $\tilde\psi \in S_{k,\alpha}$ with $\|\tilde\psi - \psi_*\|_{C^{k,\alpha}} < \delta$ satisfies $\tilde\psi = c \psi_* + c_0$ ($c > 0$, $c_0 \in \mathbb{R}$). Thus $[\psi_*]$ is isolated in $\mathcal{S}_{k,\alpha}$ (and $\omega_* = \Delta \psi_*$ is isolated in $C^{k-2,\alpha}$ among mean-zero-velocity steady vorticities modulo positive scaling). Yet $\psi_*$ is approximated in $C^{k,\beta}$ for every $\beta \in (0, \alpha)$—and in particular in $C^k$—by inequivalent $C^\infty$ steady stream functions, so $[\psi_*]$ is not isolated in $\mathcal{S}_k$.

## Method and scope of verification

All proofs in `proof.md` are self-contained analytical PDE arguments using only classical analysis and PDE theorems; no unrefereed preprint or prior submission is used as a black box. For Theorem 5, we perturb an anisotropic cellular mode $\sin(\kappa_1 x)\sin(\kappa_2 y)$ ($0 < \kappa_1 < \kappa_2$) by a center-desingularized lacunary Weierstrass vorticity law (frequencies $9^r$ and $3\sqrt{2}\cdot 9^r$), extract single frequencies via a band-limited $\operatorname{sinc}^4$ wavelet to force streamline tangency down to the centers, deduce $\tilde\psi = c\psi_* + c_0$ from speed variation along streamlines, rule out center shifts via the 2D Newtonian potential, and close the saddle-corner balls via streamline exit and the $H^1 \to H^{-1}$ scaling bound of Lemma 5.1.

The standalone offline script `verify.py` does not replace reading the analytical PDE proofs; it checks all exact algebraic/differential identities, closed-form integrals (including the 2D Kapitza WKB expansion and simple-saddle asymptotic with 4 moving-curve cross-checks), Hölder/scaling exponents, wavelet B-spline support and moment/tail bounds, lacunary Diophantine bounds, odd polynomial jet matching ($m = 1, \dots, 6$), and explicit geometric/numerical inequalities used in `proof.md` (352 exact checks across 7 groups, using only Python `fractions`, `sys`, and `sympy`, with zero floating-point literals and zero `assert` statements).

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0). From a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands exit with status 0, empty stderr, and stdout matching `check_output.txt` byte-for-byte.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete statements, proofs, open-question summary, and references.
- `verify.py` — standalone offline exact/symbolic verification script.
- `check_output.txt` — exact stdout captured from the clean-directory replay of `verify.py`.
- `log.md` — chronological UTC-timestamped work log (prior-art checks, attempts, and verification).
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders left for the submitter).

## Sources

- [1] T. M. Elgindi, *Dynamics of Ideal Fluid Flows*, arXiv:2511.16254v2 (2025; Proc. ICM 2026, Vol. 5, pp. 285–306, DOI 10.1137/25m1807137) — https://arxiv.org/abs/2511.16254v2
- [2] T. D. Drivas and T. M. Elgindi, *Singularity formation in the incompressible Euler equation in finite and infinite time*, arXiv:2203.17221v2 (2022; EMS Surv. Math. Sci. 10 (2023), 1–100, DOI 10.4171/EMSS/66) — https://arxiv.org/abs/2203.17221v2
- [3] T. M. Elgindi and Y. Huang, *On the flexibility of 2D Euler steady states*, arXiv:2604.12962v2 (2026) — https://arxiv.org/abs/2604.12962v2
- [4] A. Enciso, A. J. Fernández, and M. Nualart, *Isolated yet highly unstable 2D Euler equilibria*, arXiv:2611.09444v2 (2026) — https://arxiv.org/abs/2611.09444v2
- [5] D. Titov, accepted partial result for PC-10037 (issue #3365, 2026-12-19, commit `16b30cd8de91f36d473bdd70203eb854c0a9487e`) — https://github.com/OpenRSI-Foundation/physics-commons/issues/3365 and https://github.com/DTitovAI/physics-commons-research/tree/16b30cd8de91f36d473bdd70203eb854c0a9487e/pc-10037-steady-bands
