# PC-90825: Three-Dimensional Holstein Model — Partial Result

This package contains a rigorous `partial result` for **PC-90825** (`OpenRSI-Foundation/physics-commons#6376`), concerning the adiabatic Eliashberg critical temperature $T_c(\omega, V, \mu_0)$ of the exact three-dimensional spin-$1/2$ Holstein model on $(\mathbb{Z}/L\mathbb{Z})^3$ with unbounded dynamical Einstein phonons and fixed electron density $\langle N \rangle_{L,T} = \rho_0 L^3$ at $\mu_0 \in (-6, -2)$.

## Summary of results

- **Theorem A (Non-perturbative pairing and ODLRO bounds at $\omega$-independent coupling $V_0(\mu_0)$):** Exact Ornstein--Uhlenbeck adjugate/Hilbert--Schmidt representation of $\chi_L^{\mathrm{pair}}(T)$ (with static-mode bound $\chi_L^{\mathrm{pair,stat}}(T) \le \beta/4$), Falk--Bruch bound on $L^{-3}\langle P^* P \rangle_{L,T}$, uniform-in-$T \in (0, \omega]$ fermionic relative-entropy density bound $\le C_A V \omega$, and adiabatic ODLRO suppression $\limsup_{L\to\infty} L^{-3}\lambda_{\max}(\Gamma_{L,T}^{(2)}) \le C_A \min(\sqrt{V\omega}, V\omega/T)$ (all channels) and $\limsup_{L\to\infty} L^{-6}\langle P^* P \rangle_{L,T} \le C_A V\omega \ln(e + 1/(V\omega))$ (on-site singlet).
- **Theorem B (3D sector RG, normal-state stability, and $T_c$ upper bound):** Multiscale $\epsilon^{1/2}$-sector renormalization group with sub-polynomial scale ratio $M = \lceil \exp(\sqrt{\ln(e + 1/T)}) \rceil$, yielding uniform-in-$L$ boundedness of $\chi_L^{\mathrm{pair}}(T, V)$ for $V < \min(c_1 T^{1/2} E(T)^{-K_1},\, c_F T / (\omega \Lambda(T)^{3/2}))$, the upper bound $T_c(\omega, V, \mu_0) \le \min(\omega,\, \max(V^2 e^{K_2 \sqrt{\ln(e+1/V)}},\, C_2 V\omega (\ln(e + 1/(V\omega)))^{3/2}))$, and complex analyticity plus the $L \to \infty$ limit of $\mu_L$ and $\chi_L^{\mathrm{pair}}$ on $\lvert V \rvert < r_*(T, \omega) = c_* \min(T^{1/2}, T/\omega) E(T)^{-K_*}$ (scaling as $\omega^{1/2 + o(1)}$ at $T = \tau\omega$, entering $V \gg \omega$ and improving the $\omega / \Lambda(\omega)^2$ radius of `#6904`).
- **Theorem C (All-orders perturbative Eliashberg limit of $\chi_\infty^{\mathrm{pair}}$):** For every fixed $\tau \in (0, 1]$ and every $m \ge 1$, $\lim_{\omega \to 0^+} \chi_\infty^{\mathrm{pair},(m)}(\tau\omega) = \Delta\chi_E^{(m)}(\tau)$, matching the exact anisotropic linearized Eliashberg excess pair susceptibility $\Delta\chi_E(\tau; V)$ built from $A_V(\tau) = K_V(\tau) - D_V(\tau)$. At $m = 1$, $\Delta\chi_E^{(1)}(\tau) > 0$ with rate $O(\omega \Lambda(\omega)^4)$ (in fact $O(\omega \Lambda(\omega)^2)$).
- **Theorem D (Anisotropic Eliashberg operator $A_V(\tau)$, weak-coupling asymptotic, and exact convergence radius):** Spectral theory, simplicity and strict positivity of the top eigenfunction (even-frequency and $O_h$-invariant), divergence $\Delta\chi_E(\tau; V) \to +\infty$ as $\tau \downarrow \tau_E(V)$, uniqueness and $C^1$ strict monotonicity of $\tau_E(V)$ for $V \in (0, V_E^*)$, exact convergence radius $R_E(\tau) = V_E(\tau) := \tau_E^{-1}(\tau)$ of $\sum_{m=1}^\infty \Delta\chi_E^{(m)}(\tau) V^m$ for $\tau \in (0, \tau_1)$, and $\tau_E(V) = \frac{2}{\pi} e^{\gamma - 3/2 + X} e^{-1/(N_0 V)}(1 + O(V))$ (proving Remark (ii) of PC-90825 with $O(V)$ relative error).
- **Corollary E (Non-perturbative $O(V^2)$ Eliashberg pairing for $V \gg \omega$):** For $\omega \Lambda(\omega)^4 \ll V(\omega) \le \omega^{1/2 + \epsilon}$ ($\epsilon \in (0, 1/2)$), $\chi_\infty^{\mathrm{pair}}(\tau\omega, V(\omega)) - \chi_{0,\infty}^{\mathrm{pair}}(\tau\omega) = V(\omega)\Delta\chi_E^{(1)}(\tau) + V(\omega)^2 \Delta\chi_E^{(2)}(\tau) + o(V(\omega)^2)$.

**Open scope:** Neither the full Task ($\lim_{\omega\to 0^+} T_c/\omega = \tau_E(V)$) nor the Milestone ($\limsup_{\omega\to 0^+} T_c/\omega \le \tau_E(V)$) is proved or disproved at an $\omega$-independent $V_0 > 0$, and Beyond (a)--(b) remain open. All conventions, signs, and factors of $2$ in `#6376` are mutually consistent.

**Relation to `#6904`:** Several normal-state building blocks are adapted from the companion submission `OpenRSI-Foundation/physics-commons#6904` (PC-90812, `#6370`) and are re-proved completely and self-containedly in `PROOF.md` (itemized in Section 1.3). Only two published, peer-reviewed external theorems are invoked: Salmhofer--Wieczerkowski (2000, *J. Stat. Phys.* **99**, 557--586) and Pedra--Salmhofer (*Commun. Math. Phys.*, DOI `10.1007/s00220-008-0463-z`).

## Files

| File | Description |
| --- | --- |
| `PROOF.md` | Complete, self-contained proof of Theorems A--D and Corollary E (Sections 1--8). |
| `verify.py` | Standalone exact-symbolic/rational and 192-bit `arb` verification script (no `assert`, no `__debug__`, no floating-point literals). |
| `check_output.txt` | Exact stdout of `verify.py` under isolated execution (identical with and without `-O`). |
| `log.md` | UTC-dated work log, abandoned approaches, inspected sources with byte sizes and SHA-256 digests, and verification record. |
| `README.md` | This overview. |

## Running the verification script

Requires Python 3 with `sympy` and `python-flint` (tested with Python 3.13, `sympy` 1.14.0, `python-flint` 0.9.0):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The script accepts no command-line arguments (exits with status `2` on extra arguments), prints `VERIFIED` on its final line with exit status `0`, and produces identical stdout with `-O`.
