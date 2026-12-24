# PC-90708: Rigorous Entanglement, Symmetry-Breaking, and Spectral-Gap Bounds for the 2D Spin-1/2 XY Model

This package contains a self-contained, computer-assisted **partial result** toward PC-90708 (Physics Commons issue #5712). All computed inequalities are certified in exact integer/rational arithmetic and ball arithmetic (`python-flint` `arb`).

## Results

For $L \in 4\mathbb{N}$, let $H_L = -\sum_{\{i, j\} \in E(\Lambda_L)} (S^x_i S^x_j + S^y_i S^y_j)$ on the square torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$, let $\Omega_L$ be the Perron--Frobenius ground state in $S^z_{\mathrm{tot}} = 0$, let $A_L = \{0, \dots, L/2 - 1\} \times \mathbb{Z}/L\mathbb{Z}$ with $B_L = \Lambda_L \setminus A_L$, and let $\rho_L = \operatorname{Tr}_{B_L}|\Omega_L\rangle\langle\Omega_L|$ and $S_L = -\operatorname{Tr}(\rho_L \ln \rho_L)$.

1. **Theorem 1 (Unique global ground state).** For every even $L \ge 4$ and every $m \ne 0$, $E_0(L; m) > E_0(L; 0)$, so $\Omega_L$ is the unique global ground state of $H_L$ (resolving the remark in the PC-90708 statement), invariant under all torus automorphisms and global $\sigma^x$-flip $P_x$. Moreover, $Z_{L, m}(\beta) \le Z_{L, 0}(\beta)$ for all $\beta > 0$, and the reflected, $B_L$-flipped coefficient matrix of $\Omega_L$ is real symmetric, positive semidefinite, and equals $\rho_L^{1/2}$.
2. **Theorem 2 (Exact coefficient $1/2$ for number entropy and entanglement asymmetry; Rényi lower bound).** For all $L \in 4\mathbb{N}$:
   - $\langle S^z_i S^z_j \rangle \le 0$ for all $i \ne j$ ($-1/16 \le w_z \le 0$), $s_L = L^{-4}\langle (S^x_{\mathrm{tot}})^2 \rangle > 1/50$ for all $L \in 4\mathbb{N}$, $s_L > 1/32$ for all $L \ge 1600$, and $\liminf_{L \to \infty} m_2(L) \ge 0.26$.
   - $\frac{1}{30000}\, L \ln L \le \operatorname{Var}_{\Omega_L}(S^z_{A_L}) \le 424\, L (\ln L)^2$, and $\mathbb{P}_{\Omega_L}(J_A < \delta L^2) \le 21\, \delta^{1/60}$ for all $L \ge 1600$ and $\delta \ge L^{-1/2}$.
   - For the canonical-phase-projected density matrix $\rho_{A_L, 0}$ (with $\mathcal{G}(\rho_{A_L, 0}) = \rho_L$, matching all $A_L$-internal bond energies, and $\liminf_{L \to \infty} |A_L|^{-1}\operatorname{Tr}(S^x_{A_L}\rho_{A_L, 0}) = m_1 = \liminf_{L \to \infty} L^{-2}\langle |S^+_{\mathrm{tot}}| \rangle \ge 0.26/\sqrt{2} > 0.18$), setting $\Delta S_L = S(\rho_L) - S(\rho_{A_L, 0}) = D(\rho_{A_L, 0} \| \rho_L)$,
     $$\frac{1}{2}\ln L - 121\ln\ln L - 23 \;\le\; \Delta S_L \;\le\; \sup_{\sigma : \mathcal{G}(\sigma) = \rho_L} D(\sigma \| \rho_L) \;\le\; H_{\mathrm{Sh}}(S^z_{A_L}) \;\le\; \frac{1}{2}\ln L + \ln\ln L + 5.$$
     Hence $\Delta S_L / \ln L$, $H_{\mathrm{Sh}}(S^z_{A_L}) / \ln L$, $(2\Delta S_L - \Delta S_{2L})/\ln L$, and $(2 H_{\mathrm{Sh}}(S^z_{A_L}) - H_{\mathrm{Sh}}(S^z_{A_{2L}}))/\ln L$ all converge to $1/2$, and the PC-90708 Task holds iff $2 S(\rho_{A_L, 0}) - S(\rho_{A_{2L}, 0}) = o(\ln L)$, equivalently iff $2 S_{\mathrm{conf}}(\rho_L) - S_{\mathrm{conf}}(\rho_{2L}) = o(\ln L)$.
   - For all $n \in (0, \infty]$, $S_n(\rho_L) \ge S_\infty(\rho_L) \ge -\ln\max_q p_q \ge \frac{1}{300}\ln L - 5$.
3. **Theorem 3 (Unconditional two-sided bounds on $S_L$).** For every $L \in 4\mathbb{N}$, $E_0(L)/L^2 \le -0.543$ and
   $$0.0074\, L \;\le\; 2L\, D_{\mathrm{KL}}(2 w_L \| 1/2) \;\le\; S_L \;\le\; 0.061\, L^2 + 0.78\, L,$$
   strictly improving the trivial bound $0 \le S_L \le \frac{\ln 2}{2} L^2 \approx 0.34657\, L^2$ for every $L \in 4\mathbb{N}$ (and giving $S_n(\rho_L) \ge 0.0074\, L$ for all $n \in (0, 1]$).
4. **Theorem 4 (Inhomogeneous-$\beta$ reduction, companion pinned-field area law, and zero-field reduction).**
   - Inhomogeneous-$(\beta, h)$ chessboard inequality and zero-field reduction: uniform decay $\phi_L(\beta) \le C \beta^{-\gamma}$ implies $S_L \le C' L$ for $\gamma > 1$, $S_L \le C' L \ln L$ for $\gamma = 1$, and $S_L \le C' L^{2/(1+\gamma)}$ for $\gamma \in (0, 1)$; $\lim_{\beta \to \infty}\limsup_L \phi_L(\beta) = 0$ implies $S_L = o(L^2)$.
   - *Companion result ($h > 0$):* for $H_L(s) = H_L - s S^x_{\mathrm{tot}}$, $\phi_L(\beta, s) \le e((\beta s)^2 + 4\beta s + 5)e^{-\beta s}$ for $\beta s \ge 1$, giving the sharp spectral gap $E_1(L, s) - E_0(L, s) \ge s$ and the strict area law $S(\rho_L(h)) \le 7\, h^{-1/2} L$ for all $h > 0$ and $L \in 4\mathbb{N}$.
   - *Zero-field reduction:* $\limsup_L S_L/L^2 \le \frac{1}{2}[u(m_* - m_1) + e(u^2 + 4u + 5)e^{-u}]$ for all $u \ge 1$, so $m_1 \le m_*$ and $m_1 = m_*$ implies $S_L = o(L^2)$.

## Scope

This is a **partial result**. **Milestones 1, 2, 3 (the Task), and 4 of PC-90708 remain open.** Theorem 2 proves the exact coefficient $1/2$ for the number entropy and entanglement asymmetry of $\Omega_L$, not for $S_L$ itself. Theorem 3 does not establish a zero-field area law or $S_L = o(L^2)$. Theorem 4(2) applies only to a nonzero pinning field $h > 0$ (and diverges as $h \to 0^+$), so it does not resolve Milestone 1 at $h = 0$ or the reversed limit (3.88).

## Method

Theorem 1 uses an SVD inequality on the reflected, $B_L$-flipped coefficient matrix of $\Omega_L$ together with Trotter positivity of $\operatorname{Tr}(e^{-\beta H_L + i\theta S^z_{\mathrm{tot}}})$. Reflection positivity gives the inhomogeneous-$(\beta, h)$ chessboard bound, row-transfer-matrix monotonicity $Z_L(\beta)^{1/L^2} \le Z_4(\beta)^{1/16}$, and $SO(3)$-Trotter Gaussian domination for $S^x$. A two-layer $D_4$-symmetric $2 \times 2$-plaquette orthogonal circuit (for even $L \ge 6$) and a $Q_4$-symmetry block reduction of $H_4$ (132 blocks, max size 395) certify $E_0(L)/L^2 \le -0.543$ and enclose $Z_4(57/20)$, giving Theorem 3 together with complete-positivity $1 \to \infty$ multiplicativity of the single-bond transfer map and the Golden--Thompson inequality. A rotated Pauli-cone invariance yields $\langle S^z_i S^z_j \rangle \le 0$ ($i \ne j$), feeding into the infrared bound for explicit long-range order and the $\Omega(L\ln L)$ charge-variance lower bound. The $O(L(\ln L)^2)$ upper bound comes from inserting a real skew-symmetric two-mark operator weighted by a shifted-Legendre reproducing kernel into the row transfer matrix. Full and single-slice Lee--Yang zero-freeness (via a two-site gate lemma and Asano contractions) combine with the Hadamard three-lines theorem to prove the sharp gap $s$ and the $7 h^{-1/2} L$ area law, and with a $J_0$ Duhamel approximation and downward induction to give the small-ball bound on $J_A$; pairing this with the canonical phase POVM and the POVM data-processing inequality proves the two-sided $\frac{1}{2}\ln L$ bound and the Rényi lower bound.

## Files and reproduction

- `PROOF.md`: complete self-contained proof, summary of computed checks, relation to earlier work, and bibliography.
- `verify.py`: standalone verifier using only the Python standard library and `python-flint` (`arb`, `arb_mat`), with no `assert` statements and no floating-point arithmetic. Accepts `--prec` (integer in `[96, 1024]`, default `128`).
- `check_output.txt`: exact stdout from running `verify.py` at default precision `128` (`VERIFIED`, exit status `0`, zero stderr, ~3.6 min wall time and ~255 MB peak RSS on 1 core).
- `README.md`: this overview.
- `log.md`: dated UTC research and verification log, including failed approaches.

To reproduce `check_output.txt` (requires Python 3.10+ and `python-flint`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py
```

Running without `-O` produces byte-identical output. Pass `--prec 192` for a higher-precision re-check.

## Sources

Only sources opened and checked directly are cited in full in Section 10 of `PROOF.md`:

- PC-90708 problem statement, Physics Commons issue #5712 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/5712`).
- M. A. Metlitski and T. Grover, arXiv:1112.5166v2 (2015).
- F. Benini, E. García-Valdecasas, and S. Vitouladitis, J. High Energy Phys. 05 (2026) 202, doi:10.1007/JHEP05(2026)202, arXiv:2512.15898v2.
- F. G. S. L. Brandão and M. Cramer, Phys. Rev. B 92, 115134 (2015), doi:10.1103/PhysRevB.92.115134, arXiv:1409.5946v3.
- C. Rayudu and J. Takahashi, arXiv:2607.10765v1 (2026).
- C. Benassi, B. Lees, and D. Ueltschi, J. Stat. Phys. 164, 1157--1166 (2016), doi:10.1007/s10955-016-1580-2, arXiv:1510.03215v3.
- C. Benassi, B. Lees, and D. Ueltschi, Springer INdAM Series 18, 15--31 (2017), doi:10.1007/978-3-319-58904-6_2, arXiv:1611.06019v1.
- J. Fröhlich and D. Ueltschi, J. Math. Phys. 56, 053302 (2015), doi:10.1063/1.4921305, arXiv:1412.2534v2.
