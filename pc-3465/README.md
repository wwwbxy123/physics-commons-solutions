# PC-3465: Uniqueness of Toric Supersymmetric Black Holes in Five-Dimensional Minimal Gauged Supergravity

**Problem:** [PC-3465](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3465) (`PC-003465`)
**Claim:** `partial result`
**Verification:** Expert review (`no checking program for this problem`); all algebraic, differential-operator, resultant, boundary-term, and Bernstein-positivity identities are independently certified by the standalone exact script `verify.py`.

## Main Results

Starting from an exact $H$-free cubic symplectic formulation of the eighth-order Gutowski--Reall Kähler-base PDE $E[h] = 0$, we establish five unconditional theorems in `proof.md` that strictly advance past published separable uniqueness theorems (`arXiv:2105.08542`, `arXiv:2208.00896`, `arXiv:2311.06124`) and are independent of the unrefereed conformal Killing--Yano (CKY) reduction (`arXiv:2612.21238v1`, explicitly disclosed as unrefereed and not relied upon as an unconditional premise):

1. **Unconditional removal of horizon analyticity for $SU(2)$ and enhanced-symmetry ($A^2 = B^2$) uniqueness (Theorem 1).** Rewriting the twice-integrated fourth-order enhanced-symmetry ODE in $t = \ln\rho$ gives an autonomous real-analytic ODE with hyperbolic eigenvalues $\{-\alpha_+, -1, +1, +\alpha_+\}$, $\alpha_+ = \sqrt{(4+8A^2)/3} \in (2/\sqrt{3}, 2)$. An elementary exponential-weight energy monotonicity argument ($W(t) = e^{-\gamma t} Z(t)$, $\gamma = (\alpha_+ + 2)/2$) plus Picard--Lindelöf uniqueness eliminates the analyticity assumption in `arXiv:2105.08542` Theorem 1, `arXiv:2208.00896` Theorem 1, and the minimal-supergravity case of `arXiv:2311.06124` Theorem 2, and identifies $\alpha_+ = 3/2$ at $A^2 = 11/32$ as the exact $C^1$-not-$C^2$ threshold of the squashed-$S^3$ branch (`arXiv:1510.01380`).
2. **All-orders non-separable uniqueness for $A^2 \ne B^2$ Abreu-smooth horizons (Theorem 2).** Clarifying the distinction between Class I ($\tilde{g}(x^1, x^2)$ smooth at the horizon corner $(0, 0)$, as in `arXiv:2208.00896` Theorem 2 eq. (67)) and Class II (blown-up GNC smoothness in $(\rho, \eta)$), we prove exact leading-$\eta$ non-degeneracy for every $(k, j)$ when $A^2 \ne B^2$, forcing every Class I Taylor jet to `CCLP` without separability or CKY hypotheses, and ruling out all real-analytic non-`CCLP` toric black holes, black lenses, and multi-black holes with an $A^2 \ne B^2$ horizon inside the Class I ansatz.
3. **Exact non-separable Class II transverse-jet spectrum at $A^2 = B^2$ and unobstructed formal series at $A^2 = 1/6$ (Theorem 3).** We derive the closed-form eigenvalue $P(\alpha, L; A^2)$ on Legendre harmonics $\rho^{\alpha+1} P_\ell(\eta)$, certify $P(\alpha, L; A^2) > 0$ for all $A^2 L \ge 4\alpha^2 + 4$, prove generic Class II all-orders jet rigidity (and GNC-analytic local uniqueness) outside a countable measure-zero resonance set $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$, prove the sharp first-order ($k=2$) resonance ceiling $A^2_{\max}(k=2) = (16+\sqrt{106})/75 \in (0.350608, 0.350609)$, and prove via a perfect-square sandwich that at $A^2 = 1/6$ ($k=2, \ell=2$), $P(k-1, L; 1/6) \ne 0$ for all $k \ge 3, L \ge 1$ — yielding an unobstructed all-orders formal non-Calabi-type (non-separable) Class II series whose unique $k=3$ component $\frac{39}{119} c_2^2 P_4(\eta)$ breaks $(x^1, x^2)$-smoothness and separates Class I from Class II.
4. **Global linearized non-separable rigidity of the full Gutowski--Reall black hole (Theorem 4).** Around full Gutowski--Reall ($s = 1$), the eighth-order linearized PDE decouples on Legendre modes into formally self-adjoint operators $\mathcal{A}_\ell = \sum_{m=0}^4 \rho^m C_m(\theta)$. We exhibit an explicit exact rational **7-square operator factorization** of $\mathcal{A}_\ell$ whose six remainder weights are certified strictly positive on all $\epsilon = 1 - A^2 \in (0, 1)$ and $T = A^2 \ell(\ell+1) \ge 0$ via 15 strictly positive rational Bernstein vectors, with exact vanishing of all Lagrange concomitant boundary terms at $\rho \to 0^+$ and $\rho \to \infty$ (for all $\delta g = c(\eta)\rho^{-1} + O(\rho^{-1-\delta})$). This gives uniform coercivity $\langle \psi_\ell, \mathcal{A}_\ell \psi_\ell\rangle \ge \frac{71}{4320}(1-A^2)\int_0^\infty |\psi_\ell|^2 d\rho$ and forces $\delta g \equiv 0$ for **every** $A^2 \in (0, 1)$ and **every** $\ell \ge 0$, including at $A^2 = 1/6, \ell = 2$ and every other horizon resonance.
5. **Non-CKY curvature-class impossibility and zero-resonance-exclusion uniqueness (Theorem 5).** We rule out `cscK` and extremal toric Kähler bases outright and prove that any GNC-analytic toric solution with single-affine-moment-coordinate scalar curvature $R = R(c_1 x^1 + c_2 x^2)$ near the horizon must have $A^2 = B^2$ and is locally isometric to `GR` or `NH-GR` for **every** $A^2 \in (0, 1)$ with zero resonance exclusions, via the exact resultant $\operatorname{Res}_L(q_0, 6P) = 64 A^{16}\alpha^4(A^2-1)^2(\alpha+1)^2 \mathcal{W}(\alpha, A^2)$ with $\mathcal{W}(1+x, A^2) \ge 63 > 0$.

**Remaining open gap:** Full unrestricted nonlinear global uniqueness for non-separable, non-CKY, Class II GNC-smooth exteriors and large-amplitude multi-black-hole or black-lens exteriors remains open.

## Files

- `proof.md` — Complete self-contained mathematical proofs of Proposition 1 and Theorems 1--5.
- `verify.py` — Standalone offline exact verification script (Python 3.13, `sympy`, `fractions.Fraction`; zero uncertified floats, zero `assert` statements).
- `check_output.txt` — Exact deterministic stdout captured from clean-environment replays of `verify.py`.
- `log.md` — Chronological research, literature, computation, and verification log.
- `issue_draft.md` — Draft submission issue formatted for OpenRSI Physics Commons.

## Reproduction

Run `verify.py` offline in a clean single-threaded environment (requires Python 3.13+ and SymPy 1.14+):

```bash
env -i PYTHONHASHSEED=11 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with exit code `0` and empty stderr (also verified under `-W error -I -B -O` and `-W error -B -s -P -O` with `PYTHONHASHSEED=11, 22`).

## Key Sources

- Published PDFs inspected: Kunduri--Lucietti (`arXiv:1306.2517`, LRR 16 (2013) 8); Lucietti--Ovchinnikov (`arXiv:2105.08542`, CQG 38 (2021) 195019); Lucietti--Ntokos--Ovchinnikov (`arXiv:2208.00896`, CQG 39 (2022) 245006; `arXiv:2311.06124`, JHEP 05 (2024) 062); Ovchinnikov (`arXiv:2412.21114`, CMP 406 (2025) 291).
- Unrefereed preprints inspected (disclosed as unrefereed, not relied on as unconditional premises): Ovchinnikov (`arXiv:2612.21238v1`, 13 Dec 2026); Zhou (`arXiv:2611.11495v2`, 13 Dec 2026).
- Foundational citations verified via the bibliographies of the inspected PDFs: Gauntlett--Gutowski (`arXiv:hep-th/0304064`, PRD 68 (2003) 105009; Erratum PRD 70 (2004) 089901); Gutowski--Reall (`arXiv:hep-th/0401042`, JHEP 02 (2004) 006); Chong--Cvetič--Lü--Pope (`arXiv:hep-th/0506029`, PRL 95 (2005) 161301); Kunduri--Lucietti--Reall (`arXiv:hep-th/0611351`, JHEP 02 (2007) 026); Cassani--Lorenzen--Martelli (`arXiv:1510.01380`, CQG 33 (2016) 115013); Abreu (`arXiv:math/0004122`).
