# PC-90638: Stability of the 3+1 Fermionic System with Point Interactions for All $m \ge 1/10$

## Result Summary

We prove **Milestone 1** (the main task) of Physics Commons problem [PC-90638](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90638) (proposal [#5054](https://github.com/OpenRSI-Foundation/physics-commons/issues/5054)): for three identical spinless fermions of mass $1$ and one additional particle of mass $m \ge 1/10$ (mass ratio $1/m \le 10$), the Moser–Seiringer relative-coordinate quadratic form $F_\alpha$ ($N = 3$) is densely defined, symmetric, closed, and bounded from below for every $\alpha \in \mathbb{R}$, hence defines a unique bounded-from-below self-adjoint Hamiltonian.

Specifically:
- At $m = 1/10$, $T_{\mathrm{off}}(\xi) \ge -\frac{97}{100}\,T_{\mathrm{diag}}(\xi)$ for all $\mu > 0$ and all $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$.
- For every $m \ge 1/10$, with $a = (m+1)^{-1}$ and $\theta = \frac{11}{10}a \in (0, 1]$,
  $T_{\mathrm{diag}}(\xi) + T_{\mathrm{off}}(\xi) \ge \bigl(1 - \frac{97}{100}\theta\bigr)\,2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2$ and
  $T_{\mathrm{diag}}(\xi) + T_{\mathrm{off}}(\xi) \ge \frac{3}{100}\sqrt{\frac{8}{99}}\,T_{\mathrm{diag}}(\xi) \ge \frac{1}{120}\,T_{\mathrm{diag}}(\xi)$.
- For every $m \ge 1/10$ and $u \in D(F_\alpha)$: $F_\alpha(u) \ge 0$ when $\alpha \ge 0$, and
  $F_\alpha(u) \ge -\bigl(\frac{\alpha}{2\pi^2(1 - \frac{97}{100}\theta)}\bigr)^2 \|u\|_{L^2}^2 \ge -\bigl(\frac{50\alpha}{3\pi^2}\bigr)^2 \|u\|_{L^2}^2$ when $\alpha < 0$.

This extends the proved stability range for $N = 3$ to $m \ge 1/10$ (mass ratio $1/m \le 10$), improving on the uniform-in-$N$ bounds $m \ge 0.36$ (Moser–Seiringer 2017) and $m \ge 2/9$ (PC-4071 #3324) as well as the strictly stronger prior $N = 3$ bound $m > m^*(3) \approx 0.1890$ (mass ratio $1/m < 1/m^*(3) \approx 5.292$; more precisely $m^*(3) \approx 0.18897$ and $1/m^*(3) \approx 5.2918$) of Correggi, Dell'Antonio, Finco, Michelangeli, and Teta (2012, Rev. Math. Phys. 24, no. 7, 1250017; arXiv:1201.5740v1, Theorem 2.2, Definition 2.1, and Eqs. (2.16) and (2.18)). Milestones 2 ($m = 0.08$) and 3 ($m > 0.0750$) are not claimed in this Milestone 1 package (for later background on PC-90638, accepted submission #5388 records stability for $m \ge 2/25 = 0.08$ and instability for $m \le 0.0744$, and our later accepted submission #5391 proves $m > 20/267$; this proof is independent of #5388, whose repository, proof, and code were not opened or used).

## Method

1. **Partition of unity and fiber reduction:** Split $T_{\mathrm{diag}}$ using $\eta(s, q) = |s|/(|s| + |q|)$, shift to $u = s + A q$ ($A = 1/(m+2)$), drop the nonnegative even part and the shift $\mu$ by Gaussian/Laplace positivity, and rescale/rotate to $q = e_3$.
2. **Harmonic-mean and coordinate-reflection Schur bound:** Replace $\eta_0(u)$ by its antipodal harmonic mean $\eta_h(u)$, decompose the odd part orthogonally under the three coordinate reflections, and apply Schur's test with $\phi_i(u) = |u_i|\,\eta_h(u)^{-1}(u^2 + B)^{-3/2}$ where $B = C/(1 - a^2) = 341/441$. This preserves the sign cancellation of the odd kernel across all angular-momentum and parity sectors simultaneously.
3. **Feynman parameterization and axial dominance:** Evaluate the $v$-integral in closed form using Feynman parameters. By convexity of $\xi^{-3/2}$ and $\xi^{-5/2}$, all three coordinate sectors and all directions of $u$ are dominated by a single smooth, nonsingular function $\Phi(r)$ of $r = |u| \in [0, \infty)$.
4. **Exact verification:** Bound $\Phi(r)$ on $[0, 100]$ by convex-chord interpolation in the two Feynman variables ($58 \times 17$ nodes, $202$ contiguous $r$-intervals) and on $[100, \infty)$ by an explicit analytic tail bound, certified in pure Python integer/rational arithmetic (`Phi(r) <= 0.96899997 < 97/100`).
5. **Extension to all $m \ge 1/10$:** Apply concavity of the charge form $\Gamma_{a,\mu}$ in $a \in [0, 1)$ between $a = 0$ (where $T_{\mathrm{off}} \ge 0$) and $a_0 = 10/11$.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone, zero-float, exact-integer/rational verifier (Python 3 standard library only; no external data files).
- `check_output.txt` — exact output of running `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3.10+ (standard library only; runs offline in a few seconds on one core):

```bash
python3 -I -B verify.py
```

Expected final line (matching `check_output.txt`):

```text
RESULT: PASS -- Phi(r) <= 0.96899997 < 97/100 for all r >= 0.
```

## Sources

- T. Moser and R. Seiringer, *Stability of a fermionic $N+1$ particle system with point interactions*, Commun. Math. Phys. **356** (2017), 329–355, https://arxiv.org/abs/1609.08342.
- X. Huang, Physics Commons PC-4071 #3286, https://github.com/OpenRSI-Foundation/physics-commons/issues/3286.
- X. Zhang and Z. Cui, Physics Commons PC-4071 #3324, https://github.com/OpenRSI-Foundation/physics-commons/issues/3324.
- B. Chen, Physics Commons PC-1130 #792, https://github.com/OpenRSI-Foundation/physics-commons/issues/792.
- Z.-H. Liang and Y. Fan, Physics Commons PC-1130 #5181, https://github.com/OpenRSI-Foundation/physics-commons/issues/5181 (https://github.com/lzh210/fermionic-stability/tree/d5998bff926a5b1699957d0890698728ab9c7822/paper).
- M. Correggi, G. Dell'Antonio, D. Finco, A. Michelangeli, and A. Teta, *Stability for a system of $N$ fermions plus a different particle with zero-range interactions*, Rev. Math. Phys. **24** (2012), no. 7, 1250017, doi:10.1142/S0129055X12500171, https://arxiv.org/abs/1201.5740 (theorem and equation numbering verified against arXiv:1201.5740v1; the published journal text was not opened).
- Y. Sultan Abylkairov, Physics Commons PC-90638 #5388, https://github.com/OpenRSI-Foundation/physics-commons/issues/5388 (cited for background comparison from issue and catalog metadata only; repository, proof, and code not opened or used).
