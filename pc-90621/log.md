# Work Log: PC-90621 (Shear mode critical wavenumber of the linearized hard-sphere Boltzmann operator)

All timestamps are UTC. Paths are relative to the project working directory.

## 2026-12-23T06:31Z — Setup and problem reading
- Read `problem.md` (PC-90621, proposal issue #4227) and the submission instructions.
- Problem: $L = -\nu + K$ on $L^2(\mathbb{R}^3)$, $M(\xi) = (2\pi)^{-3/2} e^{-|\xi|^2/2}$, collision kernel $|(\xi - \xi_*)\cdot\omega|$ over $\omega \in S^2$, $\nu(s) = 2\pi[\sqrt{2/\pi} e^{-s^2/2} + (s + 1/s)\operatorname{erf}(s/\sqrt{2})]$, $\nu_0 = 4\sqrt{2\pi} \approx 10.026513$.
- $B_k = L - i k \xi_z$ on shear sector $S$ ($m = 1$, $\ell \ge 1$).
- Known rigorous bounds: $23/20 \le k_c \le 10^6$. Reported numerical: $k_c \approx 11.9$, $g \approx 6.97$, $\mu \approx 0.0896$.
- Milestones: $k_c \le 20$ (success), $k_c \le 13$; $k_c \ge 5.5$, $k_c \ge 10$; enclosure width $\le 1$; endpoint $\lambda(k) \to -\nu_0$ as $k \to k_c$.

## 2026-12-23T06:32Z — Prior-art check
- Web searches for `"shear mode" "hard-sphere" "critical wavenumber" linearized Boltzmann operator`, `PC-90621`, `hard-sphere-shear-kc`, `zenodo.org` and preprint repositories (`lefttosolve`, `hexagonmath`, `aixiv`, `airr.science`), `Kogelbauer Karlin`, `Ilya Karlin 2026`, and `Pekeris Alterman` / `Siewert` rigid-sphere scattering kernel.
- Fetched `https://arxiv.org/abs/2609.09548` (Ilya Karlin, Sep 2026, "Bargmann-Fock Representation and Global Estimates for the Linearized Hard-Sphere Boltzmann Operator"): studies the $k=0$ collision operator in Bargmann-Fock form, no $k_c$ bound.
- Search summaries also mentioned `arXiv:2610.17123` (Karlin, 2026) and a 2024 paper by Kogelbauer and Karlin (not opened and not cited in the proof); no rigorous numerical bound on the 3D hard-sphere shear-mode $k_c$ was found superseding $23/20 \le k_c \le 10^6$.
- Fetched proposer's `PROOF.txt` (commit `979bbb1632f0fd6fbe11e7b39a381a7f9bafeb48`) to confirm conventions ($d^2 = 2$, $S$ = $m=1$ azimuthal sector, $\psi_0 = (\xi_x + i\xi_y)M^{1/2}/\sqrt{2}$, $\mu \approx 0.08957$).
- Verified `python-flint` 0.9.0 is available with `arb`, `acb`, `arb_mat`, `acb_mat`, `acb.integral`.

## 2026-12-23T06:34Z — Exact kernel derivation and initial numerical exploration
- Derived Grad/Carleman kernels:
  - $k_1(\xi, \eta) = (2\pi)^{-1/2} |\xi - \eta| e^{-(|\xi|^2 + |\eta|^2)/4}$
  - $k_2(\xi, \eta) = 4 (2\pi)^{-1/2} |\xi - \eta|^{-1} \exp(-|\xi-\eta|^2/8 - (|\xi|^2 - |\eta|^2)^2/(8|\xi-\eta|^2))$
  - Checked $(K M^{1/2})(0) = (8\sqrt{2\pi} - 4\sqrt{2\pi}) M^{1/2}(0) = \nu_0 M^{1/2}(0)$.
- Noted $-K_1 \ge 0$ on $S$ (since $\int M^{1/2} f = 0$ for $m=1$ and $|\xi-\eta|$ is conditionally negative definite).
- Noted $\xi_z$-parity splitting $S = S_e \oplus S_o$ with $S_e = \bigoplus_{\ell \text{ odd} \ge 1} S_\ell$ and $S_o = \bigoplus_{\ell \text{ even} \ge 2} S_\ell$, giving the self-adjoint Schur complement $H(k, \lambda) = A_e(\lambda) + k^2 \xi_z A_o(\lambda)^{-1} \xi_z$ whenever $A_o(\lambda) = \nu + \lambda - K_o > 0$.
- Running `work/explore1.py` (floating-point exploration only) to check collision invariants, $\mu$, spectrum of $K_\ell$ and $-L_\ell$ for $\ell = 0..8$, and $k_c$.

## 2026-12-23T06:36Z–06:53Z — Key structural discoveries and numerical checks
- `work/explore1.py` & `work/explore2.py`:
  - Split-at-diagonal collision-invariant checks at $r \in \{0.1, 0.5, 1, 2, 4\}$: max error $1.6 \times 10^{-12}$.
  - Galerkin ($R=15$, 12 panels, deg 3): $\ell=1$ eigenvalues of $-L$ start at $0.00000, 6.96876, 9.23585, 9.88337$; $\ell=2$ starts at $9.60944, 9.97204, 10.02219$; viscosity $\mu = 0.08956808$.
  - Discovered/proved $K_2 \ge 0$ (both via $\sigma$-representation and via the exact Gaussian-integral identity $k_2(\xi, \eta) = \frac{2}{\pi} \int_{-\infty}^\infty e^{i\alpha|\xi|^2/2} e^{-(1/8+\alpha^2/2)|\xi-\eta|^2} e^{-i\alpha|\eta|^2/2}\, d\alpha$, verified to $10^{-14}$). Together with $-K_1 \ge 0$ on $S$, $K = K_2 - K_1 \ge 0$ on all of $S$.
  - Real-part bound $\lambda_{\max}(K^{1/2} W_k K^{1/2})$ is already $0.8989 < 1$ at $k = 20, \lambda = -\nu_0$.
- `work/explore3.py`:
  - Saddle-point Schur complement of $I - K^{1/2}(W - iZ)K^{1/2}$: $\mathcal{S}(k, \lambda) = I - T_{ee} + T_{eo}(I - T_{oo})^{-1} T_{oe} = I - K_e^{1/2} Q_o K_e^{1/2}$, where $Q_o = W - Z M_o(K_o) Z$.
  - Along the entire shear branch $k \in [0, k_c)$: $\|T_{oo}\| \in [0.196, 0.413] < 1$, $\lambda_2(T_{ee}) \in [0.615, 0.775] < 1$, $\lambda_2(\mathcal{S}) \in [0.372, 0.407] > 0$, and $\partial_\lambda \lambda_1(\mathcal{S}) \in [0.029, 0.060] > 0$ (staying $\approx +0.0307$ down to $\lambda = -\nu_0 + 10^{-6}$).
  - Alternating convergence of $k_c$ with $L$: $L=6: 11.898$, $L=8: 11.952$, $L=10: 11.970$, $L=12: 11.976$, $L=16: \approx 11.980$.
- **Bound A** (from Gaussian-integral identity + Rodrigues positivity + Dawson bound + 3D Hardy inequality): $0 \le K_{2,\ell} \le m_{2,\ell}(r) = \frac{C_1 r^2}{(\ell+1/2)^2 + \kappa^2 r^2}$ on all of $(0, \infty)$. For $\kappa^2 = 0.3$, $C_1 \approx 34.73$; already gives $m_{2,\ell}(r) < D(r) = \nu(r) - \nu_0$ for all $\ell \ge 6$ (at $\ell=12$: $\le 0.45$, $\ell=16$: $\le 0.33$).
- **Bound B** (large $r$): $|K_{2,\ell}(r,s)| \le K_{2,0}(r,s) \le \frac{8\pi}{rs} e^{-|r^2-s^2|/4} \implies K_{2,\ell} \le \frac{32\pi}{r}$ by Schur's test.
- **Bound C** ($-K_{1,\ell}$): $I_{K1} = \int_0^\infty r^3 e^{-r^2/2} / D(r)\, dr \approx 0.65368284$.
- **Exact semiseparable representation** of $\tilde K_{2,\ell}(a, b) = a b K_{2,\ell}(a, b)$ ($a \le b$) of rank $\lfloor \ell/2 \rfloor + 1$ (verified to $10^{-16}$ against quadrature), and exact $\ell$-independent diagonal jump $J_\ell(r) = 8\pi[\sqrt{2/\pi} e^{-r^2/2} + r \operatorname{erf}(r/\sqrt{2})]$.
- `work/explore4.py`, `work/explore5.py`, `work/explore6.py`:
  - Point-Nyström lacked orthogonality to the smooth shear mode (requiring ~80-160 nodes for $\epsilon \sim 0.005$); switched to **Nyström-Galerkin** $K_{\ell, N} = K_\ell P_N (P_N K_\ell P_N)^{-1} P_N K_\ell$, which gives $0 \le K_{\ell, N} \le K_\ell \le K_{\ell, N} + Q_N K_\ell Q_N$ with $Q_N$ suppressing the smooth-mode coupling to $O(h^{2d+2})$ while needing only $\rho_{\ell, i} < D(r_i)$.
  - Schur integral $S_\ell(r)$ of $|H_{\ell, 12}|$ with weight $p(r) = \sqrt{1 + 1/r}$ is $\approx J(r)$ for all $\ell \le 12$ (does not grow with $\ell$).
  - Floating-point preview of Bound A tail enclosure at $\lambda = -\nu_0 + 10^{-7}$: $L=8 \implies [11.74, 12.34]$, $L=10 \implies [11.89, 12.11]$, $L=12 \implies [11.94, 12.04]$, $L=16 \implies [11.97, 11.995]$, with $\|T_{oo}\|_{\text{up}} \approx 0.206$.
  - Benchmarked `python-flint`: `arb_mat` $200\times 200$ at 128-bit is 60 ms; 1000 `arb_series` (cap 12, 256-bit) is 143 ms.
- Next: build `work/verify_engine.py` in rigorous `python-flint` ball arithmetic using Taylor models with Cauchy remainders, exact angular moment recurrences, and Gershgorin/congruence PSD certification.

## 2026-12-23T06:55Z–07:30Z — Rigorous ball-arithmetic verifier development
- `work/verify_engine.py`: certified global constants for $\kappa^2 = 3/10$ ($C_1 \le 35.076066$, $I_{K1} \le 0.745962$), verified exact rational moment vanishing $\sum_m Q_{\ell, j, m}/(2m + 2n + 1) = 0$ ($0 \le n < j$) for $\ell = 1, \dots, 16$, and checked `sup m_l/D` ($\ell = 6: 0.92781$, $\ell = 8: 0.68108$, $\ell = 12: 0.44506$, $\ell = 16: 0.33066$).
  - Initial Cauchy remainder at $\ell = 12$ ($c = 1.5$, $K = 20$) was too large (`3.18e+01`) because moments were bounded by $\|Q_{\ell, j}\|_1$; fixed by summing exact truncated moments up to $N_{\mathrm{ps}} = 70$ with $K_{\mathrm{hi}} = 48$, $K_{\mathrm{tm}} = 16$, $\rho = 4$, reducing the product error to $10^{-18}$–$10^{-14}$.
- `work/verify_v1.py`:
  - Run 1 failed at $\ell = 6$, panel $[3.0, 3.7]$ (`rho/D = 1.3309 >= 1`, `max_S = 654`) because sub-panels had $c\delta \le 1.0$ and diagonal boxes included $a > b$. Tightened sub-panel splitting to $\delta/c \le 1/20$, $c\delta \le 13/20$ and evaluated $H_{\ell, 12}$ on $m_{\mathrm{sub}} \times m_{\mathrm{sub}}$ sub-boxes ($v \ge u$ on diagonal sub-panels).
  - Run 2 passed $\ell = 1, \dots, 9$ and failed at $\ell = 10$, panel $[2.35, 3.0]$ (`rho/D = 1.0516 >= 1`) under the 3-way split with $\alpha_{\mathrm{mid}} = 4$.
- `work/verify_fast.py`:
  - Switched $\ell \ge 8$ to direct Bound A ($Q_\ell K_\ell Q_\ell \le Q_\ell \tilde m_\ell Q_\ell$, no 3-way split, no $S_\ell$, active panels ending at $6.8$), and bounded $-K_{1,\ell}$ with the bounded weight $\widetilde D(r) = \min(D(r), D(10))$ so all remainder operators $B_e, B_o, T_e, T_o$ are bounded on $L^2$.
  - Run 1 hit a `TypeError` dividing `arb_poly` by `arb`; replaced by multiplication by `arb(1) / delta`.
  - Run 2 (with $r_1 = 0.004$) passed all 12 kernel sectors $\ell = 1, \dots, 12$ and initialization, then was stopped during step 1 to replace the slow $Q_{N, i}$ projection with the exact identity $Q_{N, i} = \mathbf{1}_{I_i} - P_{N, i}$, fuse multi-weight symmetric block assembly, set $r_1 = 1/100$, and replace the loose $(0, r_1)$ majorant with $T_{\sigma, 0} = (1 - \gamma_\sigma)^{-1} B_{\sigma, 0}$ and $W T_{\sigma, 0} W \le \frac{\gamma_\sigma}{1 - \gamma_\sigma} W$.
- Drafted self-contained proof (`work/proof_v1.md`).

## 2026-12-23T07:35Z–07:45Z — Audit, hardening, and v1 verification run
- Audited `work/verify_fast.py` against the proof and produced the standalone `verify.py` in the v1 release package:
  - Replaced the crude $P_\ell''(1)$ bound on $M_\ell' = \sup_{\mu \ne 0} (y_\ell(\mu)/\mu)^2$ (e.g., $6825$ at $\ell = 6$) with 256-bit `arb` evaluation of $\frac{2\ell+1}{2\ell(\ell+1)}(1-u)q_\ell(u)^2$ on 400 uniform subintervals of $[0, 1]$ (giving $26.6613$ at $\ell = 6$, $99.3395$ at $\ell = 12$ with directed rounding).
  - Used the $k$-based $(0, r_1)$ bound for $Z_0 T_{e, 0} Z_0$ on $S_o$ for all $k > 0$ and $s_1 \ge 0$ (removing $C_{q0}$).
  - Replaced all 24 `assert` statements with explicit `require()` / `RuntimeError` checks so verification remains active under `python -O`; added exact `Fraction` sub-panel splitting and partition-continuity checks, a midpoint diagonal-jump consistency check per sector, directed-rounding decimal formatters, and `--timings` (stderr only, keeping stdout deterministic).
  - Verified software versions: Python 3.13.18, `python-flint` 0.9.0, `numpy` 2.5.5.
- Updated `work/proof_v1.md` to match `verify.py` (Sections 1.2, 5, 6.1–6.3, 7.1–7.4).

## 2026-12-23T07:50Z–08:47Z — Exact two-limb `int64` acceleration and certified v1 run
- The initial pure-`arb_mat` run of `verify.py` (saved as `work/verify_v1_slow.py`) passed steps 1 and 2 (`step 1: [0, 1.84e-4], oo>=0.8082, S0>=+0.005446, Sd>=+0.005452, e_Tv1<=1.1e-08`; `step 2: [1.84e-4, 9.568e-4], oo>=0.8082, S0>=+0.005201, Sd>=+0.005226`) with radial-block assembly taking 90–103 s CPU per step; stopped it to accelerate radial-block accumulation without changing rigor.
- Replaced radial-block accumulation in `verify.py` with exact two-limb overflow-checked `numpy.int64` fixed-point arithmetic (25-bit limbs, Python-`int` overflow guards strictly below $2^{60}$ and $2^{61}$, all quantization and shift-truncation errors bounded in `arb`, diagonal blocks symmetrized), set `K_w_hi = 36` with 256-bit angular moment recurrences and adaptive backward-recurrence padding `n_pad` in `[8, 220]`, and made the `y_l_over_mu_sup_sq` docstring raw (0 warnings under `-W error`, 0 `assert` statements, 70 `require()` calls).
- Unit-checked `_integrate_block_multi` against direct 128-bit `arb_mat` (relative discrepancy $1.4 \times 10^{-13}$ to $4.1 \times 10^{-13}$, within certified relative bound $6.6 \times 10^{-12}$ to $1.15 \times 10^{-11}$), `exact_i64_dot` bit-for-bit against `fmpz_mat` at boundary $\pm 2^{25}$, `pow2_arb` for exponents in `[-500, 500]`, and directed-rounding formatters. Updated `proof.md` Section 7 to match (and restored the explicit $\alpha_\infty$ factor in the Section 6.1(3) prose for $\ell \le 7$).
- Noted at 08:11Z the concurrent/earlier open submission #5331 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/5331`, posted `2026-12-23T07:57:47Z`, claiming $k_c \le 38$). This submission does not use, copy, or rely on #5331; recorded the note in `issue_draft.md`.
- Ran the final standalone verifier from the release directory (started `2026-12-23T08:02Z`, finished `2026-12-23T08:46Z`, exit code `0`):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    nice -n 10 python -B -O -u verify.py 61/5 --timings > check_output.txt 2> ../work/v1_timings.txt
  ```
  - Steps 1 and 2 matched the pure-`arb_mat` run (`work/verify_v1_slow.py`) to every printed digit.
  - Initialization: `L=12, L2=24, K_u=12, K_f=12, K_w_hi=36, work_prec=128, r1=1/100, rm=10, rcut=13, 26 gal, 116/146 subs`; `nu0 in [10.0265130985, 10.0265130986]`, `C1<=35.076066`, `I_K1<=0.745962`; `Ne=302, No=285`, `||P0_e||<=1.08e-01`, `||P0_o||<=7.23e-02`, `||P0_o_div||<=2.91e-01`, `||Pinf_e||<=1.88e-12`, `||Pinf_o||<=3.96e-13`, `eps_inf<=(0.6005, 0.6801)`.
  - Summary: `covered [0, 10.0265130995] >= [0, nu0] (nu0 <= 10.0265130986) in 37 contiguous intervals`; `max_gam<=(0.3990, 0.2943), min_oo>=0.7757, min_S0>=+0.001439, min_Sd>=+0.001886`; `e_step<=1.1e-08` on all 37 steps; `CERTIFIED: k_c <= 61/5 (12.2000) in 37 intervals.`
  - Timings (stderr): `init total wall=124.02s cpu=54.24s`, `cover wall=2549.6s total_cpu=1967.1s`.
