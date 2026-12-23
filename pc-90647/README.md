# PC-90647: Uniqueness of the Bound State of $\mathrm{Ps}^-$ and Symmetric Coulomb Three-Body Systems with $m_i / m_d \le 1$

- **Problem:** PC-90647 (proposal [#5053](https://github.com/OpenRSI-Foundation/physics-commons/issues/5053)), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90647
- **Milestones achieved:** **Milestone 1** ($\mathrm{Ps}^-$, $m_i / m_d = 1$) and **Milestone 2** (all $m_i / m_d \le 1$, including the infinite-mass limit $m_i / m_d = 0$) — full solution.

## Result

For every $m_i > 0$, every $m_d \in [m_i, \infty]$ (mass ratio $\sigma = m_i / m_d \in [0, 1]$), and every nonzero charge $q$ (in particular unit charges $|q| = 1$), the centre-of-mass-removed internal Coulomb Hamiltonian $H_{\mathrm{int}}(m_i, m_d, q)$ acting on all of $L^2(\mathbb{R}^6)$ (domain $H^2(\mathbb{R}^6)$, no exchange-symmetry restriction imposed) satisfies
$$
\dim \operatorname{Ran} \mathbf{1}_{(-\infty, -\mu q^4 / 2)}\!\left(H_{\mathrm{int}}(m_i, m_d, q)\right) = 1, \qquad \mu = \frac{m_i m_d}{m_i + m_d}
$$
(with $\mu = m_i$ for $m_d = \infty$). Thus $H_{\mathrm{int}}$ has **exactly one** eigenvalue $E_0$ strictly below the two-body threshold $-\mu q^4 / 2$, and it is **simple**, spatially symmetric under exchange of particles 1 and 2, and satisfies $E_0 \le -\frac{323247}{631072}\,\mu q^4$. For $\mathrm{Ps}^-$ ($m_i = m_d = 1$, $|q| = 1$), the threshold is $-1/4$ and $E_0 \le -\frac{323247}{1262144} < -\frac{1}{4}$.

This extends Hill's (1977) uniqueness bound $\sigma < 0.21010636$ (quoted as $0.210101636$ in the problem statement via Armour, Richard, and Varga 2005) to the full interval $\sigma \in [0, 1]$. No claim is made about eigenvalues at or above $-\mu q^4 / 2$.

## Method

1. **Scaling, existence, and affine interpolation.** Rescaling yields $H_{\mathrm{int}} \cong \mu q^4 H_t$ with $t = \sigma/(1+\sigma) \in [0, 1/2]$ and $H_t = (1 - 2t)H_0 + 2t H_{1/2}$. The Chandrasekhar trial function $\phi = e^{-|r_1|-|r_2|/4} + e^{-|r_1|/4-|r_2|}$ gives the exact rational upper bound $-323247/631072 < -1/2$ for all $t \in [0, 1)$. Proving $H_0 + \frac{1}{2} \ge 0$ and $H_{1/2} + \frac{1}{2} \ge 0$ (in the quadratic-form sense) on the **same** codimension-1 subspace $H^1(\mathbb{R}^6) \cap \{e_0 \otimes e_0\}^\perp$ yields $\dim \operatorname{Ran}\mathbf{1}_{(-\infty, -1/2)}(H_t) \le 1$ for all $t \in [0, 1/2]$ without invoking the HVZ theorem.
2. **One-particle Coulomb bounds (Lemma 1).** Using Barta's identity with the exact 2s/2p functions of $-\frac{1}{3}\Delta - \frac{1}{|r|}$ and explicit 6-term rational Slater witnesses, we prove $-\frac{1}{3}\Delta - \frac{1}{|r|} + \frac{1}{4} + \frac{5}{2}|e_0\rangle\langle e_0| \ge 0$ on $H^1(\mathbb{R}^3)$ and $-\frac{1}{3}\Delta - \frac{1}{|r|} + \frac{19}{80} \ge 0$ on $\{e_0\}^\perp$.
3. **Endpoint $t = 0$ ($\mathrm{H}^-$).** Decomposing relative to $e_0$ and completing the square against $1/|x_1 - x_2|$ with weight $1/S(r)$ reduces both exchange sectors to 1D radial forms. All $L \ge 1$ close by Hardy + Cauchy–Schwarz; $L = 0$ closes by the Green's-matrix step-function method.
4. **Endpoint $t = 1/2$ ($\mathrm{Ps}^-$).** An exact two-channel Jacobi kinetic identity splits the remainder kinetic energy into two copies of $-\frac{1}{3}\Delta$ plus $\frac{1}{12}|\nabla_1 - \nabla_2|^2$. Completing the square in the remainder against $1/|r_1 - r_2|$ cancels the $1/|r_1 - r_2|$ singularity in the exchange kernel. In the symmetric sector, the leftover weight $\frac{1}{40} + \frac{1}{12 r_{12}^2}$ and $\psi_+ \perp e_0 \otimes e_0$ give a positive rank-one penalty ($d_G < 10/3$). In the antisymmetric sector, restricting $f \perp h_0$ for $h_0(\rho) = \pi^{-3/4} e^{-|\rho|^2/2}$ removes the near-null mode of $I - \mathcal{S}$, and a rank-one Sherman–Morrison completion of the square ($s_0 < 1/8$) gives a 1D radial form. Both $d_G$ and $s_0$ are bounded using exact integer polynomial convolution (`fmpz_poly`) on separable Hylleraas triangle integrals. The substitution $s = |r_1| + |r_2|$ eliminates all $1/|r_1|$ and $1/|r_2|$ singularities in the partial-wave kernels. All $L \ge 3$ close by Hardy + Schur; $L \in \{0, 1, 2\}$ close via exact Green's matrices, $O(h^2 + \Delta s^2)$ cell-average enclosures (Jensen/secant and Popoviciu covariance), and a posteriori Cholesky + Gershgorin SPD certification.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone offline verifier (Python standard library + `python-flint`; zero floating-point arithmetic in any certified step; no external certificate file; raises `RuntimeError` instead of `assert`, so identical under `-O`).
- `check_output.txt` — exact stdout of `verify.py` captured from a clean directory.
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders for submission metadata and unchecked consent boxes).

## Reproduction

Requires Python 3 (tested on Python 3.13.18) and `python-flint` (tested on `0.9.0`). No network access or external data files are used.

```bash
python3 -I -B verify.py
```

The stdout is deterministic and matches `check_output.txt` byte-for-byte (including under `python3 -I -B -O verify.py`). Pass `--timing` to print per-part wall-clock timings to stderr without altering stdout. Typical single-core runtime is about 2.5 minutes (measured: 140 s user CPU, 154 s wall clock).

## Sources

1. R. N. Hill, *J. Math. Phys.* **18**(12), 2316–2330 (1977), https://doi.org/10.1063/1.523241 (abstract/metadata only; context, not used in proof).
2. R. N. Hill, *Phys. Rev. Lett.* **38**(12), 643–646 (1977), https://doi.org/10.1103/physrevlett.38.643 (abstract/metadata only; context, not used in proof).
3. E. A. G. Armour, J.-M. Richard, and K. Varga, *Phys. Rep.* **413**(1), 1–90 (2005), https://doi.org/10.1016/j.physrep.2005.02.003, https://arxiv.org/abs/physics/0411204 (abstract/metadata only; context, not used in proof).
4. H. Liang, "Absence of binding for the helium anion," arXiv:2611.19370v2 (2026), https://arxiv.org/abs/2611.19370 (methodological inspiration only; not used in proof).
