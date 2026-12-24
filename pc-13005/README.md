# PC-13005: Large-Data Threshold Geometry of Weakly Extremal Spherical Black Holes

- **Problem:** PC-13005 (PC-013005) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-13005
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`)

## Summary of Results

This package proves four unconditional, self-contained results and one conditional result toward PC-13005 (Question 1.16 of arXiv:2603.10378v1) for the spherically symmetric 4D Einstein–Maxwell–neutral scalar field (EMSF) system on $\mathcal{C} = (\{u_0\} \times [1, \infty)) \cup ([u_0, u_1] \times \{1\})$, $L = u_1 - u_0 > 0$. Full unrestricted parts (1) and (2) remain open.

1. **Theorem 1 (unconditional):** Using an exact $r^{-3}$ Morawetz sum-of-squares identity and an $r$-weighted estimate, $M_\infty(\Psi) = \varpi_{\mathcal{H}^+}(\Psi)$ holds for every $\Psi \in B = \mathfrak{M}_{\mathrm{black}}$ (resolving the remaining weakly extremal case left open in Remark 3.40, p. 62, of arXiv:2603.10378v1, which notes the weakly subextremal case $r_{\mathcal{H}^+} \neq |Q|$ was already known, via a unified proof on all of $B$), so $E = \mathfrak{M}_{\mathrm{weak\,ext}} = \{\Psi \in B : M_\infty = |Q|\}$. Every $\Psi \in E$ converges uniformly to extremal Reissner–Nordström on $\{r \ge |Q| + K\sqrt{\eta |Q|}\}$ without assuming $Y\phi$ bounds or $\kappa \sim 1$ on $\mathcal{H}^+$. Every $\Psi \in \mathfrak{M}_{\mathrm{weak\,sub}} \setminus \mathfrak{M}_{\mathrm{marg\,black}}$ has trapped spheres arbitrarily close to $\mathcal{H}^+$; $M_\infty, \varpi_{\mathcal{H}^+}, P_\infty, r_{\mathcal{H}^+}$ are globally continuous on $B$; $E = E^+ \sqcup E^-$ and $E \cup \mathfrak{M}_{\mathrm{marg\,black}}$ are closed (closedness of $\mathfrak{M}_{\mathrm{marg\,black}}$ alone remains open); and $\partial B \subset E \cup \mathfrak{M}_{\mathrm{marg\,black}}$.
2. **Theorem 2 (unconditional):** (2A) Every eventually non-radiating $\Psi \in E$ ($M_{\mathcal{I}^+}(u_*) = |Q|$ for some $u_* < u_{\mathcal{H}^+}$) lies in $\partial B$. (2B) Every $\Psi \in \mathfrak{M}_{\mathrm{marg\,black}}$ with $\varpi_\circ \neq 0$ (including $E \cap \mathfrak{M}_{\mathrm{marg\,black}}$) whose $v^p \partial_v^2(v\phi_{\circ,\mathrm{out}})$ is uniformly continuous on $[1, \infty)$ lies in $\partial B$ ($p \in \{2, 3\}$; for $p = 2$, automatic whenever $v^3 \partial_v^2(v\phi_{\circ,\mathrm{out}})$ is bounded).
3. **Theorem 3 (unconditional):** Large-data coherent-extraction criterion: any $\Psi_0 \in E$ obeying $\eta_0(V_k) \le C_0 V_k^{-29/10}$, $\eta_+(V_k) \le C_0 V_k^{-5}$, $\eta_1(V_k) \le C_0 V_k^{-4}$, and $|J_\chi(V_k)| \ge c_0 V_k^{-49/20}$ along $V_k \to \infty$ (with $W_k = V_k^{11/20}$) lies in $\partial B$, in both the $p = 2$ norm ($O(V_k^{-1/2})$) and the $p = 3$ norm ($O(V_k^{-1/20})$), via a late-time reflected wave on $C_{\mathrm{out}}$ with exact exponent margin $7/160$ ($-99/20$ versus $-799/160$).
4. **Theorem 4 (unconditional):** (4A) At $\Psi_\pm = (0, M + L, M, \pm 1) \in E \cap \mathfrak{M}_{\mathrm{marg\,black}}$, $\partial B \cap \{\phi_\circ = 0\}$ is locally $C^{1,1}$ and not $C^2$ ($\partial_{r_\circ}^2 g$ jumps from $0$ to $-1/M^2$), and $\partial B$ is not a $C^2$ codimension-one submanifold of the full Banach manifold (confirming Remark 1.17 of arXiv:2603.10378v1 in the $C^2$ category; this does not refute part (2) for $E$). (4B) $M_{\mathcal{I}^+}(u_0) = A(x) + B(x) Q^2$ satisfies $\partial_{|Q|}(M_{\mathcal{I}^+}(u_0) - |Q|) \le -e^{-I(\infty)} < 0$ whenever $r_\circ \ge |Q|$, whereas an explicit compactly supported $C^2$ bump with $r_\circ = 2L < 4L = Q$ gives $2B(x_*)(4L) > 52/45 > 1$, $\partial_{|Q|}|P_{\mathcal{I}^+}(u_0)| < 0$, and finite-$\rho_\circ$ exit from $\mathfrak{M}(\mathcal{C})$ at $Q_+ \in (4L, 7L)$.
5. **Theorem 5 (conditional on unrefereed arXiv:2603.10378v1, Theorems 5.13 and 5.14):** (5A) For $M_0 \in (L/100, 10L/995)$, $E \cap \mathcal{U} = \partial B \cap \mathcal{U}$ is a disjoint pair of $C^1_b$ codimension-one graphs containing points with arbitrarily large $\|\phi_{\circ,\mathrm{in}}\|_{C^2}$ on $[u_0 + \frac{995}{10}M_0, u_1]$. (5B) If $\Psi_0 \in E$ induces seed data inside the small-data cylinder on a shifted cone at $v = V \ge 1$ with $r_0(u_0, V) - r_0(u_1, V) > \frac{995}{10}M_0$, then $\Psi_0 \in \partial B \cap \overline{\operatorname{int}(B)}$.

Both the $v^2$ weight of equation (3.21) and the $v^3$ weight referenced in Remark 3.23 of arXiv:2603.10378v1 are tracked explicitly, as is the $\varpi_\circ > 0$ restriction of PC-13005 relative to Definition 3.20.

## Contents

- `proof.md` — Full statements, self-contained EMSF preliminaries, proofs of Theorems 1–5, scope/limitations, and references.
- `verify.py` — Standalone offline symbolic and exact-rational verification script (Python standard library `fractions`, `sys`, plus `sympy`; 153 checks). Note that `verify.py` verifies algebraic identities, rational constants, and exponent inequalities; it is not a formalization of the analytic PDE arguments, and SymPy internals are used for symbolic algebra (at runtime SymPy 1.14.0 makes internal `evalf` and `Float` calls, though `verify.py` contains zero user-level float literals or `evalf` calls) while all rational inequalities are checked in exact `fractions.Fraction` arithmetic.
- `check_output.txt` — Exact output of `verify.py` (153 checks passed; verified byte-identical across four clean-directory runs).
- `log.md` — Chronological UTC work log of literature checks, proof attempts, and verification runs.
- `issue_draft.md` — Draft Physics Commons solution issue with submitter placeholders.

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0), with no network access:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

(If SymPy is installed in a virtual environment, invoke that environment's `python` binary.) Each command prints `ALL 153 CHECKS PASSED.` and matches `check_output.txt` byte-for-byte.

## Source Used

- Y. Angelopoulos, C. Kehle, and R. Unger, *The moduli space of dynamical spherically symmetric black hole spacetimes and the extremal threshold*, arXiv:2603.10378v1 (11 March 2026, unrefereed preprint; arXiv v1 abstract, HTML, and PDF opened and checked; all equation/page citations refer to the v1 PDF): https://arxiv.org/abs/2603.10378 and https://arxiv.org/pdf/2603.10378v1
