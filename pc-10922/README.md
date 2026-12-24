# PC-10922: Allowed operator spectrum of a de Sitter future-boundary dual

**Claim:** `partial result`
**Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-10922

## Summary of Results

We prove five perturbative spectral restrictions on boundary primary operators $(\Delta, J)$ ($\Delta \in \mathbb{C}$, $J \in \frac{1}{2}\mathbb{Z}_{\ge 0}$) for a candidate Euclidean-conformal description at the future boundary $\mathcal{I}^+$ of $\mathrm{dS}_4$ ($d = 3$, $\widetilde{G} = \mathrm{Spin}_0(1,4)$) reducing to Einstein gravity, separating three distinct regimes (full proofs, known-versus-new table, and open items in `proof.md`):

1. **WFU/KFT two-point spectrum (Theorem 1).** Extending [arXiv:2510.21701](https://arxiv.org/abs/2510.21701) via a self-contained Chu–Vandermonde evaluation of the Fourier-space $\mathrm{Spin}(3)$ two-point kernel (Lemma 1): scalar tachyons $\Delta \in (3+k, 4+k)$ ($k \in \mathbb{Z}_{\ge 0}$) are sign-definite on $\mathbb{R}^3$ but have exactly $\binom{k+3}{3}$ wrong-sign real modes on global $S^3$ (and $\frac{1}{6}(k+1)(k+2)(2k+3)$ zero modes at $\Delta = 3+k$); every integer spin $J \ge 1$ with real $\Delta \notin [1, 2] \cup \{2, \dots, J+1\} \cup (-J - \mathbb{Z}_{\ge 0})$ has a phase-independent helicity-$0$ vs. helicity-$\pm 1$ sign flip on $\mathbb{R}^3$ (including the CRT-real limit at $\Delta = \frac{3}{2}+n$, $n \ge 1$); complex conjugate bosonic pairs with $\Delta = \sigma + i\mu$ ($\mu \ne 0$) are never strictly normalizable for $\sigma \ne \frac{3}{2}$ and are strictly normalizable at $\sigma = \frac{3}{2}$ iff $\operatorname{Re} a > \frac{1}{2}|c + \overline{\tilde{c}}|\kappa_J(\mu)$; and conserved/partially conserved points $\Delta = 2+t$ ($0 \le t \le J-1$) require CRT phase $f \propto (-1)^t$ (so $(-1)^{J-1}$ for conserved spin $J$; noting also $i^{d+1} = -i^{d-1}$ in place of $i^{d-4}$ in eq. (4.13) of arXiv:2510.21701).
2. **Universal sub-conformal scalar obstruction under group averaging (Theorem 2).** For every true scalar UIR (intrinsic parity $+1$) with $\Delta \in (0, 1) \cup (2, 3)$ ($0 < m^2 < 2H^2$), setting $\Delta_- = \min(\Delta, 3-\Delta)$ and $N = 3$ for $\Delta_- \in (\frac{1}{3}, 1)$ or $N = \lceil 3/\Delta_- \rceil - 1 \ge 8$ for $\Delta_- \in (0, \frac{1}{3}]$, the explicit Bose-symmetric, parity-even, $K^N$-finite state $|\psi_N\rangle = (C_2 - \Sigma(3-\Sigma))|0\rangle^{\otimes N}$ has an $L^1(G)$ matrix coefficient and strictly negative group-averaging norm bounded above by $-\frac{6 C \Sigma^2 (3-\Sigma)}{(\Sigma^2-1)(\Sigma+3)} < 0$ (proved without analytic continuation). Paired with the parity-even two-graviton singlet $|\psi_{gg}\rangle$ (exact norm $\frac{2}{3} > 0$), no nonzero positive-semidefinite RAQ rigging map exists on any $\hat{\mathcal{A}}_G$-invariant $L^1(G)$ domain containing both states (even with parity gauged; for a pseudoscalar, the $\mathrm{SO}_0(1,4)$ obstruction is unchanged, while odd-$N$ states are parity-odd and vanish under $\mathrm{O}^+(1,4)$ averaging). Such scalars remain compatible with a restricted $\Sigma > 3$ domain.
3. **Complete three-particle complementary-series signature classification (Theorem 3).** Using a Bochner–Hecke factorization $\mathcal{M}_{J_1, J_2, J_3} = S_{23} S_1$ and a closed-form parity-sector determinant, we prove unconditional $L^1(G)$ convergence and strict positivity of rank $\dim W^\epsilon$ on $\mathrm{SO}(4)$-invariant, parity-$\epsilon$, $K^3$-finite states (algebraic tensor product of single-particle $K$-finite subspaces) for all $\Sigma > 3 - L_{\min}^\epsilon$, and classify the exact signature of $\mathcal{M}^\epsilon$ on every open chamber of the complementary-series box (only $(0,0,0)^+$, $(0,0,1)^+$, and $(0,J,J)^+$ ever lose positivity; $(0,0,0)^+$ has a re-entrant positive chamber $\Sigma \in (0, 1)$, $\min_i \delta_i > 0$; $(0,J,J)^+$ has signature $(J, 1)$ on $\Sigma \in (2, 3)$, $\delta_2, \delta_3 > 0$, realized by explicit $L^1(G)$ states, and $(J+1, 0)$ when $\min(\delta_2, \delta_3) < 0$).
4. **Graviton-dressed WDW selection rules and exact norms (Theorem 4).** Lowest-$\widetilde{K}$-type matrix element $(\cosh\frac{\lambda}{2})^{-2(J+1)}$ and formal degree $d(\mathcal{U}_{J,J-1}^\pm) = \frac{1}{4}J(4J^2-1)$ ($d = \frac{15}{2}$ for $J = 2$, matching Dixmier 1961 and Takahashi 1963, with a short $\mathrm{Sp}(1,1)$ Poisson-kernel proof for integer $J \ge 1$ and $J = \frac{1}{2}$), plus a direct Cayley-chart chirality sign proof fixing $H(\mathcal{U}_{J,t}^\pm) = \{\pm(t+1), \dots, \pm J\}$ for all integer $J \ge 1$ (resolving Remark 3.4 of arXiv:2406.11349 for $n = 3$); exact nullness of $L^1(G)$ $K^2$-finite states in $\mathcal{C}_{\Delta,0}^{\otimes 2}$ for $\Delta \in (\frac{1}{2}, \frac{3}{2})$; exact two-graviton-plus-scalar norm $\frac{1}{360}\Gamma(\Delta+3)\Gamma(6-\Delta) > 0$ for all $\Delta \in (0, 3) \cup (\frac{3}{2}+i\mathbb{R})$; and exact three-particle helicity selection rules on $\widetilde{K}^3$-finite states showing $\mathcal{U}_{2,1}^\pm \otimes \pi_1 \otimes \pi_3 = 0$ when $J_1 + \max|H(\pi_3)| < 2$ and $\mathcal{U}_{2,1}^+ \otimes \mathcal{U}_{2,1}^- \otimes \pi_1 = 0$ for all $J_1 < 4$ (using the spin-$p$ label $J_1 = p \le 3$ for $\mathcal{V}_{p,0}$; including mixed-helicity three-graviton sectors), with a strictly positive one-dimensional space for $\mathcal{P}_{\frac{3}{2}+i\mu, J_1}$ at integer $J_1 \ge 4$.
5. **$O(G_N H^2)$ WDW-constraint non-conservation of $\hat{T}_{ij}$ (Theorem 5).** A universal Belinfante Casimir identity and (under the single-primary multiplet-recombination ansatz for the temporal-gauge in-in metric momentum $\hat{T}_{ij}$) the exact matter-sector formula $\gamma_T(\Delta, J) = -\frac{G_N H^2}{15}\frac{\nu}{\sin(2\pi\nu)}(2J+1)[(J+\frac{1}{2})^2 - \nu^2][\Delta(3-\Delta) - J(J+1)]$, matching the 4d Weyl-anomaly ratio $1 : 3 : 12$ (conformal scalar, Weyl fermion, Maxwell), the Stückelberg identity at $J = 1$, $\nu \to \frac{1}{2}^-$, and exhibiting a $C_2 = 0$ sign flip and a simple pole $+\frac{G_N H^2}{60\pi}\frac{(J-1)J(J+1)(J+2)(2J+1)}{1/2 - \nu}$ at the Higuchi bound for integer $J \ge 2$.

## Method and Files

- `proof.md` — self-contained proofs, conventions, known-versus-new table, open questions, and full bibliography (19 sources; 4 unrefereed preprints are cited for context and comparison only and never used as unproved inputs, with $\mathrm{Spin}_0(1,4)$ UIR facts grounded in Dixmier 1961 and Takahashi 1963).
- `verify.py` — standalone offline verification script using Python stdlib (`sys`, `fractions`), `sympy` (exact symbolic/rational algebra, with no user-level floats or `evalf` calls; no claim is made that SymPy internals avoid floating-point heuristics), and `python-flint` (exact `fmpq` and rigorous `arb`/`acb` ball arithmetic, including `acb.integral` with explicit analytic tail bounds and certified symmetric-pivoted $LDL^T$ signatures).
- `check_output.txt` — exact stdout of `verify.py` (PC-10922 has no official checking program; this is our standalone verification output).
- `log.md` — UTC-timestamped record of prior-art screening, derivations, checks, and dead ends.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.13 (or compatible Python 3), `sympy` (tested with 1.14.0), and `python-flint` (tested with 0.9.0). From a directory containing `verify.py`, run offline:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

Compare stdout against `check_output.txt`.

## Primary Sources

Full citations, DOIs, and arXiv-versus-publisher PDF disclosures appear in Section 9 of `proof.md`. Key sources:
- [arXiv:2203.08121](https://arxiv.org/abs/2203.08121) (SciPost Phys. Comm. Rep. 1 (2024))
- [arXiv:2306.00090](https://arxiv.org/abs/2306.00090) (JHEP 12 (2023) 159)
- [arXiv:2301.04146](https://arxiv.org/abs/2301.04146) (Phys. Rev. D 111 (2025) 045001)
- [arXiv:2507.15926](https://arxiv.org/abs/2507.15926) (JHEP 01 (2026) 004)
- [arXiv:2510.21701](https://arxiv.org/abs/2510.21701) (JHEP 06 (2026) 234)
- [arXiv:gr-qc/9902045](https://arxiv.org/abs/gr-qc/9902045) (Class. Quant. Grav. 16 (1999) 2489)
- [arXiv:2406.11349](https://arxiv.org/abs/2406.11349) (Adv. Math. 491 (2026) 110868)
- J. Dixmier, Bull. Soc. Math. France 89 (1961) 9–41, [DOI 10.24033/bsmf.1558](https://doi.org/10.24033/bsmf.1558)
- R. Takahashi, Bull. Soc. Math. France 91 (1963) 289–433, [DOI 10.24033/bsmf.1598](https://doi.org/10.24033/bsmf.1598)
- [arXiv:2610.24073](https://arxiv.org/abs/2610.24073) (unrefereed preprint, 2026)
- [arXiv:2509.18888](https://arxiv.org/abs/2509.18888) (unrefereed preprint, 2025; v3 2026)
