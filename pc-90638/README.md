# PC-90638: Stability of the 3+1 Fermionic System with Point Interactions for All $m > 20/267$

## Result Summary

We prove **Milestones 1, 2, and 3** (stability) of Physics Commons problem [PC-90638](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90638) (proposal [#5054](https://github.com/OpenRSI-Foundation/physics-commons/issues/5054)): for three identical spinless fermions of mass $1$ and one additional particle of mass $m > 20/267$ (equivalently, mass ratio $1/m < 13.35$, with $20/267 \approx 0.074906 < 0.0750$), the Moser–Seiringer relative-coordinate quadratic form $F_\alpha$ ($N = 3$) is densely defined, symmetric, closed, and bounded from below for every $\alpha \in \mathbb{R}$, hence defines a unique bounded-from-below self-adjoint Hamiltonian.

Specifically:
- At $m_0 = 20/267$ ($a_0 = 267/287$), $\Gamma_{a_0, \mu}(\xi) \ge \Gamma_{a_0, 0}(\xi) \ge 0$ for all $\mu \ge 0$ and all $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$.
- For every $m > 20/267$, with $a = (m+1)^{-1}$, $\theta = a/a_0 = \frac{1+m_0}{1+m} \in (0, 1)$, $1 - \theta = \frac{m - m_0}{m + 1} > 0$, and $c(m) = \frac{2\sqrt{2}}{3}(1 - \theta) > 0$, we have for all $\mu > 0$ and all $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$:
  $\Gamma_{a, \mu}(\xi) \ge \sqrt{1 - \theta}\,2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2$ and $\Gamma_{a, \mu}(\xi) \ge c(m)\,T_{\mathrm{diag}}^{a, \mu}(\xi)$ (i.e., $T_{\mathrm{off}}^{a, \mu}(\xi) \ge -(1 - c(m))\,T_{\mathrm{diag}}^{a, \mu}(\xi)$).
- For every $m > 20/267$ and $u \in D(F_\alpha)$: $F_\alpha(u) \ge 0$ when $\alpha \ge 0$, and $F_\alpha(u) \ge -\frac{\alpha^2}{4\pi^4(1 - \theta)}\|u\|_{L^2}^2$ when $\alpha < 0$.
- In particular, the $3+1$ system is stable for every $m \ge 0.0750$ ($1 - \theta \ge 1/11481$, Milestone 3), at $m = 0.08$ ($1 - \theta = 34/7209$, Milestone 2), and at $m = 0.1$ ($1 - \theta = 67/2937$, Milestone 1).

This extends the proved $3+1$ stability range from $m \ge 0.36$ (Moser–Seiringer 2017), $m \ge 2/9$ (PC-4071 #3324, uniform in $N$), and $m \ge 1/10$ (earlier PC-90638 submission #5338) to $m > 20/267$ (mass ratio $< 13.35$), close to the numerical four-body Efimov threshold $1/m_c \simeq 13.384$ (Castin–Mora–Pricoupenko 2010). No claim is made about instability or the sharp value of $m_c$.

## Method

1. **Concavity and Mellin reduction:** Joint concavity of $\Gamma_{a, \mu}$ in $(a, \mu)$ between $a = 0$ and $a_0 = 267/287$ (taking $\mu_1 \downarrow 0$) reduces strict coercivity and semiboundedness for all $m > 20/267$ and $\alpha \in \mathbb{R}$ to $\Gamma_{a_0, 0} \ge 0$. A Mellin transform in $|q|$ and complex conjugation reduce this to $2 P_S (\mathcal{K}_o - \mathcal{K}_e) P_S \le I$ for all $S \ge 0$, decomposed into body-fixed $SO(3) \times \text{parity}$ sectors $(L, P)$.
2. **Faddeev–Sherman–Morrison reduction and Loewner bounds:** We reduce to $J^*(\mathcal{S} - |z\rangle\langle z|) J \le I$ for a factor $J$ with $J J^* \ge \mathcal{T}_o = \mathcal{K}_o(I - \mathcal{K}_o)^{-1}$ and (in $L^P = 1^+$) a single rank-one repulsive vector $v_e$ drawn from $\mathcal{K}_2 + \mathcal{K}_4 \le \mathcal{K}_e$. The singular $p$-wave resolvent $T_1 = K_1(I - K_1)^{-1}$ (where $(1 - \lambda_1)^{-1} \le 74.5871$) is enclosed from both sides by a rank-$35$ variational Loewner bound, and odd partial waves $K_\ell$ ($\ell \le 17$) are bounded below by Nyström operators, with all infinite-dimensional remainders controlled by weighted Cauchy–Schwarz trace bounds.
3. **Holomorphic feature maps and analytic quadrature:** An explicit Laplace/power-series feature map makes each reduced partial-wave kernel $g_\ell$ a holomorphic reproducing kernel on $\Omega = \{w \in \mathbb{C} : 2\operatorname{Re} w + C > 2a|w|\}$, yielding coefficient-free complex-strip bounds for piecewise Chebyshev interpolation in $s = \frac{1}{2}\ln(r^2 + C/8)$, Fejér-1 quadrature in $c$ ($N_c = 88$), trapezoidal quadrature in $x$ and $y$, and a wide $x$-strip contour shift ($v_w = 1/4$) covering all $(L, P)$ for $S \ge 50$.
4. **Complete sector coverage:** In $L^P = 1^+$, pointwise nonnegativity of $-\mathcal{K}_{\mathrm{ex}}^{(1^+)}$ reduces all $S \in \mathbb{R}$ to $S = 0$, certified via midpoint-shifted interval $LDL^T$ ($\lambda_{\max}(H_{\mathrm{eff}}) \le 50901/51200 \le 0.994161 < 1$). A 3D Peter–Weyl Hilbert–Schmidt trace identity covers intermediate $S$ ($L \ge 0$ on $[10, 50]$, $L \ge 1$ on $[6, 10]$, $L \ge 2$ on $[5, 6]$, $L \ge 3$ on $[4, 5]$) and, after subtracting certified lower bounds from $L \le 3$, all $L \ge 4$ on $[0, 4]$. The remaining sectors $0^+, 1^-, 2^\pm, 3^\pm$ are certified on finite $S$ by Frobenius bounds and midpoint-shifted Hermitian interval $LDL^*$ with Lipschitz bounds in $S$.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone, zero-float, certified ball-arithmetic verifier (`python-flint` `arb`; all checks raise `RuntimeError`, never bypassed by `-O`).
- `cert.json` — integer-only candidate vectors (402,215 bytes, scaled by $10^{12}$; untrusted input certified from scratch by `verify.py`).
- `check_output.txt` — exact stdout of running `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3.10+ and `python-flint` (tested with Python 3.13.18 and `python-flint` 0.9.0; runs offline on one CPU core in roughly 11 minutes; pass `--timing` to print progress to stderr without changing stdout):

```bash
python3 -I -B verify.py
```

Expected final line (matching `check_output.txt`):

```text
RESULT: PASS -- Gamma_{267/287, 0}(xi) >= 0 on all (L, P, S); 3+1 system is stable for all m > 20/267 (incl. all m >= 0.0750, 0.08, 0.1).
```

## Sources

- T. Moser and R. Seiringer, *Stability of a fermionic $N+1$ particle system with point interactions*, Commun. Math. Phys. **356** (2017), 329–355, doi:10.1007/s00220-017-2980-0, https://arxiv.org/abs/1609.08342.
- Y. Castin, C. Mora, and L. Pricoupenko, *Four-body Efimov effect*, Phys. Rev. Lett. **105** (2010), 223201, doi:10.1103/PhysRevLett.105.223201, https://arxiv.org/abs/1006.4720.
- Z.-H. Liang and Y. Fan, Physics Commons PC-1130 #5181, https://github.com/OpenRSI-Foundation/physics-commons/issues/5181 (https://github.com/lzh210/fermionic-stability/tree/d5998bff926a5b1699957d0890698728ab9c7822/paper).
- X. Zhang and Z. Cui, Physics Commons PC-4071 #3324, https://github.com/OpenRSI-Foundation/physics-commons/issues/3324 (https://github.com/DelicateNorman/pc-4071-impurity/blob/6b51716e708d1b816d2a264a9ca0e1268364f645/submission/proof.md).
- Earlier Physics Commons submission PC-90638 #5338, https://github.com/OpenRSI-Foundation/physics-commons/issues/5338.
