# PC-4626: Sign of the Radial Shear-Force Density in Ground-State Hadrons

- **Problem:** PC-4626 (PC-004626), https://openrsi.foundation/openrsi-physics/#commons/p/PC-4626
- **Claim:** `partial result`
- **Checker verdict:** `no checking program for this problem` (expert verification)

## Summary

We investigate whether the Breit-frame radial shear-force density $s(r)$ from the total symmetric QCD energy-momentum tensor satisfies $s(r) > 0$ for all $r > 0$ for isolated stable spin-$0$ or spin-averaged spin-$1/2$ ground-state hadrons in pure QCD at physical quark masses, separating unconditional mathematical theorems from QCD results proved under explicit HQET/OPE, perturbative, or dispersive hypotheses:

1. **Unconditional $\mathbb{R}^7$ Bochner–Schoenberg equivalence and normalization monotonicity (Theorem 1, Corollary 2).** For any continuous effective form factor $F : [0,\infty) \to \mathbb{R}$ with $|F(q^2)| \le C(1+q)^{-\alpha}$ ($\alpha > 0$), $s \ge 0$ in $\mathcal{D}'(\mathbb{R}^3\setminus\{0\})$ holds if and only if $\mathbf{k} \mapsto -F(\|\mathbf{k}\|^2)$ is positive definite on $\mathbb{R}^7$, giving the hierarchy $s \ge 0$ ($\mathbb{R}^7$) $\Rightarrow$ $p_r \ge 0$ ($\mathbb{R}^5$) $\Rightarrow$ $-\tilde D \ge 0$ ($\mathbb{R}^3$). Any failure of $s \ge 0$ in the standard $1/(2E)$ Breit-frame normalization forces a failure in the static $1/(2M)$ normalization for both spins.
2. **Unconditional finite-window and $E_7$-lattice witnesses (Theorem 3).** If $s \ge 0$ on $(0,\infty)$, then $D(0) \le F(q^2) \le c_*(-D(0))$ with $c_* \in [0.041104902481202, 0.041104902481203]$, together with $B^7$-ball, $S^6$-shell, large-$q$ ($q^6$-integrability), four-momentum $126$-root $E_7$, and shift-averaged $E_7$-lattice inequalities $-D(0) \ge \sum_{1 \le k < (Q/q_1)^2} r_{E_7}(2k)\, h_7(q_1\sqrt{k}/Q)\, F(k q_1^2)$ sampling $F$ only at $q = 0$ and finitely many momenta in $[q_1, Q)$.
3. **One-loop QCD heavy-quark GFF and HQET/OPE of singly heavy hadrons (Propositions 4–6, Theorem 7).** We derive $D_Q^{(1)}(-q^2) = C_F \alpha_s \hat d_Q(q/m_Q)$ from the QCD Feynman rules (with an elementary-antiderivative proof of the closed form, unique zero $\tau_0 \in [6.329004164036, 6.329004164037]$, and $s_Q(\rho) < 0$ for all $\rho \ge 2$), together with the static-limit Wilson-line OPE (no $\hat\Delta = 1, 2$ scalars; $s^{(0)} = -C_F\alpha_s/(4\pi r^4)$; $\delta D^{(3)} = -8 M_H \rho_D^3/(3 q^4)$) and finite-$m_Q$ matching (tree-level $O(m_Q^0)$ vanishes for $\Lambda_Q$, equals $-\xi_3(w)/M_H$ for $H_Q$; $\delta D_{\Lambda_Q}^{(2)} = -8\mu_\pi^2/(3q^2)$ and $\delta D_{H_Q}^{(2)} = -(8\mu_\pi^2 - 4\mu_G^2)/(3q^2)$ at $w \to 1$). Under explicit HQET/OPE hypotheses, $s_H \ge 0$ fails for all sufficiently large $m_Q$ in both $1/(2E)$ and $1/(2M)$.
   - **Physical $N_f = 6$ pure QCD** (electroweak interactions off; $\Lambda_t^+ = tud$, $T^0 = t\bar u$): in the conservative scenario ($\eta = 0.5$, $\mu = 2q$, $\alpha_s(m_Z^2) = 0.1171$, $\rho^2 = 3$, doubled unsuppressed $\mu_\pi^2 = 1.0\text{ GeV}^2$, $\rho_D^3 = 0.5\text{ GeV}^3$, $c_{\mathrm{rec}} = 2$, $c_4 = 1\text{ GeV}^4$), $s \ge 0$ forces $-D_{\Lambda_t}(0)/M_{\Lambda_t} \ge 1743.40\text{ GeV}^{-1}$ on $[10, 100]\text{ GeV}$ and $\ge 223158.29\text{ GeV}^{-1}$ on $[5, 100]\text{ GeV}$ (and even at $\eta = 0.9$, $\ge 335.36$ and $\ge 42926.13\text{ GeV}^{-1}$; for $T^0$ with $\xi_3 = 0.5\text{ GeV}$, $\ge 1814.49$ and $\ge 232258.22\text{ GeV}^{-1}$), far above hadronic benchmarks of $0.6\text{–}7.2\text{ GeV}^{-1}$.
   - **Physical $N_f = 5$ pure QCD** ($\Lambda_b^0$, $B^0$): the $\hat\Delta = 2$ and $\hat\Delta = 3$ corrections reduce the signal significantly; `iw/w` models give $\mathcal{B}_{E_7} \ge 9.34\text{–}46.46\text{ GeV}^{-1}$ on $[2, 8]\text{ GeV}$, while the unsuppressed `const` stress test drops to $-6.65\text{ GeV}^{-1}$ ($0.06\text{ GeV}^{-1}$ on $[2, 5]\text{ GeV}$). We classify $N_f = 5$ as a strong, lattice-testable candidate, not a settled refutation.
4. **Complementary dispersive and asymptotic-sign theorems (Theorem 8, Propositions 9–10).** General dispersive representation and Watson-lemma tail (including the spin-$0$ $1/(2E)$ pion tail $\propto -\mathrm{Re}\,D_\pi(4M_\pi^2) e^{-2M_\pi r}/r^{3/2}$), unconditional short-distance Riesz-potential scaling for $0 < \beta < 7$, and the exact anomalous-threshold $e^{-\sqrt{t_{\mathrm{anom}}}\,r}/r^2$ tail of $\Sigma^\pm$ (and strongly stable $\Sigma^0, \Xi_c'$), which is positive whenever $D_\pi(t_{\mathrm{anom}}) < 0$. Light ($u, d, s$) hadrons remain open at intermediate $r$.

## Files

- `proof.md` — complete proofs, explicit hypotheses, certified tables, caveats, and full bibliography (24 inspected sources).
- `verify.py` — standalone offline symbolic (SymPy) and certified ball-arithmetic (python-flint / Arb, 100-bit precision) verifier (384,530 checks; zero user-level floats, zero `assert` statements; note we do not claim SymPy never uses floating-point heuristics internally).
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across clean-directory replays).
- `log.md` — UTC-timestamped work log including prior-art checks, failed/ruled-out directions, and verification runs.
- `issue_draft.md` — draft submission issue for OpenRSI-Foundation/physics-commons.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). No network access or external data files are needed. Run from a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (ending with `ALL 384530 CHECKS PASSED.`), and likewise under `-W error -I -B -O` and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.

## Primary Sources

Full citations, DOIs, Crossref/INSPIRE update notes, and inspected-version disclosures appear in Section 5.3 of `proof.md`. Key catalog and input sources:

- Polyakov and Schweitzer (2018), https://arxiv.org/abs/1805.06596
- Varma and Schweitzer (2020), Phys. Rev. D 102, 014047, https://arxiv.org/abs/2006.06602
- Lorcé and Schweitzer (2025), Acta Phys. Pol. B 56, 3-A17, https://arxiv.org/abs/2501.04622
- Mejia and Schweitzer (2026), Phys. Rev. D 113, 054016, https://arxiv.org/abs/2511.21916
- Freese (2026), unrefereed preprint (context only), https://arxiv.org/abs/2609.33151
- Metz, Pasquini, and Rodini (2021), Phys. Lett. B 820, 136501, https://arxiv.org/abs/2104.04207
- Freese, Metz, Pasquini, and Rodini (2023), Phys. Lett. B 839, 137768, https://arxiv.org/abs/2212.12197
- Freese (2025), Phys. Rev. D 111, 034047, https://arxiv.org/abs/2412.09664
- Yanagihara et al. (2020), Phys. Rev. D 102, 114522, https://arxiv.org/abs/2010.13465
- Kim et al. (2021), Phys. Rev. D 103, 014015, https://arxiv.org/abs/2008.06652
- Hackett, Pefkou, and Shanahan (2024), Phys. Rev. Lett. 132, 251904, https://arxiv.org/abs/2310.08484
- Bernlochner et al. (2019), Phys. Rev. D 99, 055008, https://arxiv.org/abs/1812.07593
- Bordone, Capdevila, and Gambino (2021), Phys. Lett. B 822, 136679, https://arxiv.org/abs/2107.00604
- Gratrex et al. (2023), JHEP 04 (2023) 034, https://arxiv.org/abs/2301.07698
- Particle Data Group (2024), Phys. Rev. D 110, 030001, https://pdg.lbl.gov/2024/tables/rpp2024-sum-quarks.pdf
