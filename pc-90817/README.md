# PC-90817: Partial Results on Pair Order in Three-Dimensional Jellium

This package contains a self-contained, rigorous **partial result** for PC-90817 (`OpenRSI-Foundation/physics-commons#6398`), concerning pair off-diagonal long-range order (ODLRO) in three-dimensional jellium with the bare periodic Coulomb interaction on neutral cubes $\mathbb{T}_L$ ($L^3 = \frac{4\pi}{3} r_s^3 N$), unrestricted total spin, and the thermodynamic limit $N \to \infty$ taken first at fixed $(r_s, T)$.

## Summary of Results

Here $E_F = k_F^2 / 2 = (2\alpha_0^2 r_s^2)^{-1}$ with $\alpha_0 = (4/(9\pi))^{1/3}$, $\omega_p = \sqrt{4\pi\rho} = \sqrt{3}\, r_s^{-3/2}$, $\Gamma_{N, r_s}$ is the ground-state 2-RDM, and $\Gamma_{N, r_s, T}$ is the canonical Gibbs 2-RDM (both normalized to trace $N(N-1)$).

1. **Theorem 1 (Exact absence of ODLRO above the Fermi-plasma scale).** For all $r_s > 0$ and $T \ge 2.11 E_F + 3\omega_p$, and for all $r_s \in (0, 10^{-7}]$ and $T \ge 2.11 E_F$, there exist $\zeta \in (0, 47/100]$ (with $\zeta \le 5 \max((E_F/T)^{3/2}, (\omega_p/T)^3)$) and $N_0(r_s, T)$ such that for all $N \ge N_0(r_s, T)$:
   - $\lambda_{\max}(\Gamma_{N, r_s, T}) \le 2\zeta^2/(1-\zeta)^2 \le 4418/2809 < 1.58 < 2$, hence $\lim_{N\to\infty} \lambda_{\max}(\Gamma_{N, r_s, T})/N = 0$;
   - every $k$-RDM ($k \ge 1$, $N \ge \max(N_0, k)$) obeys exponential off-diagonal kernel decay at rate $\mu_\zeta = \sqrt{T \ln(1/\zeta)}$ and $\lambda_{\max}(\Gamma_{N, r_s, T}^{(k)}) \le k! (\zeta/(1-\zeta))^k < k!$;
   - for fixed $r_s > 0$, $\limsup_{T\to\infty} (T/E_F)^3 \limsup_{N\to\infty} \lambda_{\max}(\Gamma_{N, r_s, T}) \le 32/(9\pi)$, matching the free Fermi gas.
2. **Theorem 2 (Universal 2-RDM bounds).** For any translation- and $S_z$-invariant state $\omega$ on $\mathcal{H}_N$, $\lambda_{\max}(\Gamma_\omega) \le \min(N, 2 + \sum_{k,\sigma} \min(\gamma_{k,\sigma}, 1 - \gamma_{k,\sigma}))$ and $\lambda_{\max}(\Gamma_\omega) \le 2 S(\omega \Vert \omega_0) + \ln(1 + 2 S(\omega \Vert \omega_0)) + 3$ against any diagonal quasi-free state $\omega_0$ on Fock space (with $\operatorname{Tr}(\omega K_0) < \infty$), paired with a self-contained Poisson-binomial bound $p_N \ge (728\sqrt{N})^{-1}$ comparing canonical and grand-canonical free Fermi gases.
3. **Theorem 3 (Correlation-energy lower bound and all-$T$ ODLRO bounds).**
   - For all $r_s > 0$: $\limsup_{N\to\infty,\, N\text{ even}} \lambda_{\max}(\Gamma_{N, r_s})/N \le \min(1, 1.30\sqrt{r_s})$, and for all $T > 0$, $\limsup_{N\to\infty} \lambda_{\max}(\Gamma_{N, r_s, T})/N \le \min(1, \frac{18\alpha_0^2}{5} r_s E_F / T) \le \min(1, r_s E_F / T)$.
   - For all $r_s \in (0, 1/2]$ (even $N$): $\liminf (E_N(r_s) - E_{\mathrm{FS}, N}(r_s))/N \ge -220 \ln(1/r_s)$ Ha (effective, exact logarithmic order, unrestricted spin), $\limsup \Delta K(\gamma_{N, r_s})/N \le 880 \ln(1/r_s)$, and $\Omega(r_s) \le \limsup \lambda_{\max}(\Gamma_{N, r_s})/N \le \min(1, 58\, r_s \sqrt{\ln(1/r_s)})$.
   - For all $r_s \in (0, 1/2]$ and $T \ge 0$ (even $N$): $\limsup \lambda_{\max}(\Gamma_{N, r_s, T})/N \le \min(1, 1300\, r_s \sqrt{1 + \ln_+(E_F / \max(T, r_s E_F))})$, sharpened to $\min(1, 90\, r_s \sqrt{\ln(1/r_s)})$ for $0 < T \le r_s\sqrt{\ln(1/r_s)}\, E_F$.
4. **Theorem 4 (Finite-$T$ correlation free energy and sublinear-in-$r_s$ bound).** For all $r_s > 0$ and $T > 0$, with $\gamma = (T r_s)^{-1}$ and $\tilde T = T/E_F$, $\limsup_{N\to\infty} (F_{N,0}(r_s, T) + \langle V_N \rangle_{\omega_{N,r_s,T}^{(0)}} - F_N(r_s, T))/(NT) \le \frac{9}{2}\gamma^{6/5} + \frac{11}{5}\gamma^{13/10}/\tilde T$, and $\limsup_{N\to\infty} \lambda_{\max}(\Gamma_{N, r_s, T})/N \le \min(1, 10(r_s/\tilde T)^{6/5} + 5(r_s/\tilde T)^{13/10}\tilde T^{-1})$. In particular, for $T \ge r_s^{1/11} E_F$, this is at most $15(r_s E_F/T)^{6/5}$.

**Open parts.** The main ground-state Task, Milestone 2, and exact vanishing of $\lambda_{\max}(\Gamma_{N, r_s, T})/N$ in Milestone 1 on the sub-Fermi interval $T \in [r_s^n E_F, 2.11 E_F)$ remain open.

## Method

- **Theorem 1:** Feynman-Kac representation with a first-return cycle expansion and Schatten-Hölder slicing reduces the $k$-RDM kernels to pinned-particle partition-function ratios $Z_M[w, z'] / Z_{M+1}[z'] \le \zeta$. These are proved by induction on $M$ using a bounded Yukawa weight $Q = \tilde a e W e^{-\tilde a W} \le 1$, isolating the $m = 1$ distinguishable-particle sector (Golden-Thompson, Peierls-Bogoliubov, Brownian-bridge Jensen, and exact periodic Yukawa/Gaussian smearing) and bounding $m \ge 2$ exchange cycles via the induction hypothesis. No cluster expansion is used.
- **Theorem 2:** Decomposition into fixed pair-momentum and pair-$S_z$ sectors yields pairwise disjoint orbitals. Part (a) splits pairs by occupation; part (b) applies Klein's inequality, finite-dimensional Golden-Thompson, and a 1D Gaussian identity to the real and imaginary parts of the pair operator; part (c) uses log-concavity and fourth-moment truncation for a Poisson-binomial sum.
- **Theorem 3:** A three-way Yukawa split, an exact Fourier-space completion of squares (whose intermediate-scale $V_{-k} V_k$ term cancels the UV hole-commutator cost), and a $(2J + 2)$-rectangle dyadic partition of particle-hole space with scale-ordered $B_k B_{-k}$ bounds control $\langle V_N \rangle_\omega - E_{\mathrm{ex}}(P_N)$ in terms of $\Delta K(\omega)$. Combining with a bathtub lemma, a Sommerfeld bound, and Theorem 2 gives the $T = 0$ and $T > 0$ bounds.
- **Theorem 4:** A three-scale Fefferman-de la Llave ball decomposition, sector-wise Golden-Thompson, a discretized Gaussian Hubbard-Stratonovich representation, a finite-rank fermionic determinant bound, an 8-sublattice Hölder decoupling, and a unitary dilation concavity step convert the correlation free-energy lower bound into a relative-entropy and 2-RDM bound.

## Files

- `PROOF.md` — Complete self-contained proofs of Theorems 1-4, scope, relation to earlier work, and references.
- `verify.py` — Standalone verification script using `fractions`, `sympy`, and `python-flint` (`arb`, `acb`, `fmpq_mat`, `acb_mat` at 128-bit precision). Certifies every numerical inequality used in `PROOF.md` plus independent exact symbolic, combinatorial, and small-lattice sanity checks. Takes no arguments (exits `2` on extra arguments).
- `check_output.txt` — Exact stdout produced by running `verify.py` (identical with and without `-O`, zero-byte stderr).
- `log.md` — Dated UTC work log, including abandoned approaches, opened sources with byte sizes and SHA-256 digests, and verification results.
- `README.md` — This file.

## How to Run

Requires Python 3 (tested on 3.13.18) with `python-flint` (0.9.0) and `sympy` (1.14.0):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

(Replace `python3` with the path to a Python interpreter containing `python-flint` and `sympy` if using a virtual environment.) The script also runs identically under `-O`, prints a summary of each section, and ends with `VERIFIED` (exit code `0`).

## Sources

Only the problem statement (`OpenRSI-Foundation/physics-commons#6398`) and seven arXiv abstract pages (listed with full metadata, preprint flags, and URLs in `PROOF.md` Section 7, and with byte sizes and SHA-256 digests in `log.md`) were opened: `cond-mat/0012270`, `0904.0050`, `1511.01995`, `2210.05902` (preprint, treated as unrefereed), `2405.01386`, `cond-mat/9904122`, and `2612.34140` (unrefereed preprint). None of the seven arXiv papers is used as a logical premise in the proofs.

This package was prepared with the assistance of an AI agent.
