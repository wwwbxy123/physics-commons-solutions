# PC-90826: Holstein Random Walk (Milestone 2) and Coupled-Limit Kubo Mobility

This package presents a complete, self-contained rigorous proof of **Milestone 2** of PC-90826 (`OpenRSI-Foundation/physics-commons#6381`) together with a **coupled-limit Kubo–Mori mobility** theorem for the three-dimensional dispersive Holstein small polaron. **The full Task and Milestone 1** (which take $\eta \to 0^+$ at fixed $\lambda$ before $\lambda \to \infty$) **remain open.**

## Results

Fix any $J, \kappa, \theta > 0$ and set $T = \lambda \theta$ ($\beta = (\lambda \theta)^{-1}$), with optical dispersion $\omega_k = (1 + \frac{\kappa}{3}\sum_{j=1}^3 (1 - \cos k_j))^{1/2}$, activation constant $\epsilon_\kappa = \frac{1}{4}\int_{[-\pi,\pi]^3} \frac{1 - \cos k_1}{\omega_k^2}\frac{dk}{(2\pi)^3}$, and nearest-neighbour hopping rate $w = J^2 \sqrt{\pi / (4 \epsilon_\kappa \theta)}\, e^{-\epsilon_\kappa / \theta}$. Throughout, $L \to \infty$ runs along even integers $L \ge 4$ and is taken before $\lambda \to \infty$.

- **Theorem 1 (Milestone 2 in full, plus $\ell^1$ convergence).** Starting from the relaxed initial state $\rho_L = P_0 \otimes e^{-\beta h_0} / \operatorname{Tr}_{\mathrm{ph}} e^{-\beta h_0}$ with $h_0 = H_{\mathrm{ph}} + \sqrt{\lambda}\, q_0$:
  1. $P_\lambda(x, t) := \lim_{L \to \infty} P_{L, \lambda}(x, t)$ exists for all $\lambda > 0$, $t \ge 0$, and $x \in \mathbb{Z}^3$.
  2. With $M(\lambda) = 1000 \lceil \log \lambda \rceil$ and $S(\lambda) = (\log \lambda)^{1/4}$, for all $\lambda \ge \lambda_0(J, \kappa, \theta)$, all even $L \ge L_0(\lambda, J, \kappa, \theta)$, and all $s \in [0, S(\lambda)]$,
     $$\sum_{x \in B_M} \lvert P_{L, \lambda}(x, \lambda s) - P_{\mathrm{RW}}(x, s) \rvert + \sum_{x \in \Lambda_L \setminus B_M} P_{L, \lambda}(x, \lambda s) \le C (\log \lambda)^6 \lambda^{-3/8000},$$
     where $P_{\mathrm{RW}}(\cdot, s)$ is the law at time $s$ of the continuous-time simple random walk on $\mathbb{Z}^3$ started at $0$ jumping to each of the $6$ nearest neighbours at rate $w$.
  3. Consequently, $\sup_{s \in [0, S(\lambda)]} \lVert P_\lambda(\cdot, \lambda s) - P_{\mathrm{RW}}(\cdot, s) \rVert_{\ell^1(\mathbb{Z}^3)} \to 0$, and for every $s > 0$ and $x \in \mathbb{Z}^3$, both $\liminf_{\lambda \to \infty} \liminf_{L \to \infty} P_{L, \lambda}(x, \lambda s)$ and $\limsup_{\lambda \to \infty} \limsup_{L \to \infty} P_{L, \lambda}(x, \lambda s)$ equal $P_{\mathrm{RW}}(x, s)$.
- **Theorem 2 (Coupled-limit Kubo–Mori mobility).** For the full Gibbs state of $H_L$ (hopping included, unbounded oscillators) and any family $(\eta_\lambda)_{\lambda \ge e}$ satisfying $\lambda^{-1}(\log \lambda)^{-1/8} \le \eta_\lambda \le \lambda^{-3/4}$ for all sufficiently large $\lambda$ (including $\eta_\lambda = \tilde{\eta}/\lambda$ for every fixed $\tilde{\eta} > 0$, as well as $\lambda \eta_\lambda \to 0^+$ down to $(\log \lambda)^{-1/8}$),
  $$\lim_{\lambda \to \infty} \lambda^2 \liminf_{L \to \infty} \sigma_L(\eta_\lambda) = \lim_{\lambda \to \infty} \lambda^2 \limsup_{L \to \infty} \sigma_L(\eta_\lambda) = \frac{J^2}{\theta} \sqrt{\frac{\pi}{4 \epsilon_\kappa \theta}}\, e^{-\epsilon_\kappa / \theta}.$$
- **Open status.** The full Task and Milestone 1 (the activation law $\lim_{\theta \to 0^+} \theta \log m^\pm(J, \kappa, \theta) = -\epsilon_\kappa$) remain open because they take $\eta \to 0^+$ at fixed $\lambda$ before $\lambda \to \infty$.

## Method

After the exact Lang–Firsov transformation (which maps $\rho_L$ to $P_0 \otimes \rho_{\mathrm{ph}, L}$), we split time into mesoscopic blocks of length $h = \lambda^{1/500}$ separated by gaps $R = \lambda^{1/1000}$ and cut out the eight critical points $\{0, \pi\}^3$ of $\omega_k$ via a smooth fast-phonon cutoff. Non-stationary phase gives rapid decay of fast-phonon commutators across the gap, while a symmetric Weyl-shift factorization (with Gaussian averaging and spectral cutoff) and quantum Gaussian integration by parts decouple future blocks from the past for both the bare and Gibbs-dressed initial states. Short-block $n$-th order Dyson integrals ($n = 2, 3, 300$) are reduced to Picard iterates of a finite-volume classical Gaussian oscillatory ODE and bounded via a gauge transform, sublevel-set estimates, Jensen's formula, and Cauchy's integral formula. An iterated gap identity and stopped-order product expansion localize the electron to $B_M$ up to $t = \lambda S(\lambda)$; on $B_M$, expanding each block to third order yields the random-walk generator (Theorem 1), and combining this with a Kubo–Mori Laplace identity and subadditivity of the mean-square displacement beyond $\lambda S(\lambda)$ yields Theorem 2.

## Files

| File | Description |
|---|---|
| `PROOF.md` | Complete self-contained proof of Theorems 1 and 2 (Sections 1–9), plus relation to earlier work, role of computation, and sources (Section 10). |
| `verify.py` | Standalone verification script checking all 143 explicit scalar inequalities (`mpmath.iv` at `dps = 50` and `Fraction`), exact rational scaling exponents, SymPy symbolic identities, and free-algebra noncommutative expansions. |
| `check_output.txt` | Exact unmodified stdout of `verify.py` on the final files (ends with `VERIFIED`). |
| `README.md` | This overview. |
| `log.md` | Dated UTC work log, including opened-source digests, failed/superseded approaches, and verification history. |

## How to run

The proof itself is purely analytic; `verify.py` takes no arguments (it exits with status `2` if given any) and requires Python 3 with `mpmath` and `sympy` (tested with Python 3.13.18, `mpmath` 1.3.0, and `sympy` 1.14.0; runtime about 12 seconds per invocation on one core). Run from this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -O -W error verify.py
```

Both commands exit `0` with empty stderr and byte-identical stdout matching `check_output.txt` (143 checks passed, ending with `VERIFIED`).

## Tools and sources

Prepared with the assistance of an AI agent; symbolic, rational, and interval-arithmetic checks were run with Python 3, `mpmath`, and `sympy`.

Only the following five sources were opened (byte sizes, SHA-256 digests, and fetch timestamps are in `log.md`; none of [2]–[5] is used as a mathematical input to the proof):

1. OpenRSI-Foundation/physics-commons, Issue #6381 (PC-90826), https://github.com/OpenRSI-Foundation/physics-commons/issues/6381 (issue JSON and comments).
2. J. Devreese and S. Alexandrov, *Froehlich Polaron and Bipolaron: Recent Developments*, arXiv:0904.3682 (2009), https://arxiv.org/abs/0904.3682 (abstract page only; *Rep. Prog. Phys.* 72 (2009) 066501, doi:10.1088/0034-4885/72/6/066501).
3. M. Merkli et al., *Dynamics of a Chlorophyll Dimer in Collective and Local Thermal Environments*, arXiv:1512.08810 (2015), https://arxiv.org/abs/1512.08810 (abstract page only; report number LA-UR-15-29509, no journal citation or DOI on the abstract page; unrefereed preprint record).
4. W. De Roeck, J. Fröhlich, and A. Pizzo, *Quantum Brownian Motion in a Simple Model System*, arXiv:0810.4537 (2008), https://arxiv.org/abs/0810.4537 (abstract page only; doi:10.1007/s00220-009-0924-z).
5. W. De Roeck and A. Kupiainen, *Diffusion for a quantum particle coupled to phonons in $d \ge 3$*, arXiv:1107.4832 (2011), https://arxiv.org/abs/1107.4832 (abstract page only; no journal citation or DOI on the abstract page; unrefereed preprint record).
