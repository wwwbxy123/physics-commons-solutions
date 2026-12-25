# Research and Verification Log (PC-90834)

All timestamps are in UTC. Exploration, proof construction, and verification were carried out with an AI agent using exact integer/rational arithmetic and `python-flint` `arb` interval arithmetic.

## Chronological Work Log (2026-12-25 UTC)

- **04:45--04:50 UTC -- Problem intake and primary literature retrieval.**
  Read the PC-90834 problem statement and downloaded primary sources directly from arXiv (spaced by $\ge 15\text{ s}$, extracted via `pdftotext`):
  1. `2606.21582v1.pdf` ([GJL26], unrefereed preprint, background only).
  2. `1612.02620.pdf` ([CD18], peer-reviewed, read in full).
  Confirmed that the only unconditional prior rigorous bound in $\mathcal{S}_d(p, T)$ is Dobrushin uniqueness ($T > 4/\ln 3 \approx 3.640957$ in $d = 2$; $T > 4/\ln 2 \approx 5.770780$ in $d = 3$), that [GJL26] End Matter assumes uniqueness of $\mu_J^*$, and that [CD18] covers uniformly weak perturbations rather than sparse $O(1)$ quenched one-way bonds.

- **04:50--05:10 UTC -- Dead end 1: Monotone / RFIM lower-bound approach to the $d = 3$ Milestone (converted into Theorem 3).**
  Tested whether replacing non-reciprocal bonds by worst-case quenched external fields yields a monotone reversible random-field Ising model (RFIM) lower bound in $d = 3$ with positive magnetization at small $p$ and low $T$. Computed the exact pointwise supremum of monotone fields $\tilde{h}_i(\eta) \le h_i(\sigma)$ for all $\eta \le \sigma$: it equals $h_i^*(\eta) = \sum_{J_{ij} = +1} \eta_j - b_i^-(J)$, which has strictly negative mean field $-d p < 0$ (and every reversible ferromagnetic symmetrization forces $\tilde{h}_i^{\mathrm{ext}} \le 0$ everywhere with mean $\le -2 d p < 0$). Proved via an elementary bipartite AM--GM free-energy inequality, convexity, FKG monotonicity, and Griffiths I that every such reversible lower bound has $\mu_J^+(\eta_i) \le 0$ everywhere and $\mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ in every dimension $d \ge 1$ at all $p \in (0, 1)$ and $T > 0$ (Theorem 3).

- **05:10--05:45 UTC -- Dead ends 2--4 on pure one-way ergodicity ($p = 1$) below $T_c(\mathbb{Z}^2)$.**
  Tested several spectral and coupling approaches to $p = 1$ below $T_c(\mathbb{Z}^2)$:
  - *Global Walsh--Fourier resolvent:* Expanding $L = L_1 + \alpha_3 \mathcal{A}_3$ in Walsh characters showed that the norm of $(-L_1)^{-1}(\alpha_3 \mathcal{A}_3)$ grows with the degree $m$, preventing a uniform $L^2(\pi_0)$ contraction bound across all $m \ge 1$.
  - *Direct $L^2(\pi_0)$ perturbation with $\mathcal{A}_3^{(-4)}$:* Column sums scale with system volume $\lvert \Lambda \rvert$, failing in infinite volume.
  - *Spin-blind contact-process domination and $3 \times 3$ adversarial cross-coupling at $T_c$:* The spin-blind branching ratio at $T_c$ gave $0.4195 > \lambda_c(\mathbb{Z}^2)$, and adversarial $3 \times 3$ coupling matrices exceeded $1$ (values $1.068$--$1.141$).

- **05:45--06:20 UTC -- Breakthrough 1: Weighted Bakry--Émery calculus below $T_c$ (Theorem 1).**
  Derived the exact 4-line single-site heat-bath commutator identity (2.1) and exact mixed-derivative sign identity $w_{x, i} = +\sigma_x \sigma_i w_{i, x}$ (catching and fixing an initial minus-sign typo via finite-lattice exact checks on $3 \times 3$ tori). Observed that semigroup interpolation $G(s, \sigma) = \sum_x a_x P_{\tau - s}[\psi_x (D_x P_s f)^2](\sigma)$ requires no stationary measure and decomposes into local $3$-variable edge quadratic forms. On one-way edges, $J_{ix} = +1$ and $J_{xi} = -1$ produce partial cancellation in the cross-term $(\rho \psi_x b_1 - \psi_i b_2)$. Optimizing local spin weights $\psi(\sigma_x h_x)$ and satisfied/unsatisfied edge shares $w_{x, e}$ pushed certified exponential ergodicity to $T \ge 1000/513 < 1.95 < T_c(\mathbb{Z}^2)$ in $d = 2$ ($\varepsilon = 1/50$, $\gamma_\varepsilon \ge 3/100$, plus two-way bound $M_2 < 4/5$) and $T \ge 67/20 = 3.35$ in $d = 3$ ($\psi \equiv 1$, $\varepsilon = 1/100$, $\gamma_\varepsilon \ge 1/100$).

- **06:20--06:50 UTC -- Dead ends 5--6 and Breakthrough 2: Anti-synchronized Lyapunov coupling and multiscale quenched percolation (Theorems 2 and 2A).**
  - *Dead end 5 (Four-color overlapping conditional coupling to lift Bakry--Émery directly to $p < 1$):* Conditioning on overlapping shells introduced Bayesian collider correlations between boundary and interior clocks.
  - *Breakthrough 2a (Anti-synchronized Lyapunov coupling):* Constructed the shared-blind plus anti-synchronized residual coupling (total clock rate $\Lambda_{\mathrm{clk}} = 2 - p_{\mathrm{indep}} \le 2$), which yields exact healing rate $c_i(\sigma) + c_i(\eta)$ on disagreeing sites while preserving exact one-step blind wipes. Exploiting the exact one-way satisfaction identity $\sum_{i \in \Delta} a_i = 0$ with Lyapunov functional $\Phi(\Delta) = \lvert \Delta \rvert + \frac{3}{25} P(\Delta)$ and Lagrange multiplier $\mu(\beta) = -\frac{7}{10}\beta$ (replacing an initial constant $\mu = -6/25$ that failed near $\beta = 0$) certified negative drift $< -7/1000$ for all $T \ge 59/20 = 2.95 < T_{\mathrm{Dob}}^{(2)}$.
  - *Dead end 6 (Single-scale halo percolation and multi-step freezing):* Single-scale halo bounds $W(k) \sim k \log k$ fail because $k$-site caterpillars percolate in $d = 2$; freezing bad cubes for duration $H_{n-1}$ creates a non-convergent tower of exponentials. Also checked whether Klein (1994) could be retrieved from Project Euclid, encountered anti-bot headers, and immediately stopped without attempting any bypass.
  - *Breakthrough 2b (Self-contained multiscale quenched space-time oriented percolation):* Replaced any external percolation citation with a completely self-contained multiscale proof on scales $R_{n+1} = R_n^{d+1}$, $r = d + 2$, $\beta_d = d(d+1)(d+2) + 2$, $H_n = \lceil \exp(R_n^{(2d+1)/(2(d+1))}) \rceil$, combining an exponentially tilted first-exit moment induction $\mathcal{M}_n(x, l) \le 1$ (eliminating horizontal-jump correlation issues via pure forward tower-property conditioning on disjoint time intervals) with one-step blind-refresh wipes in Case 2 (eliminating the tower-of-exponentials issue).

- **06:53--07:15 UTC -- Breakthrough 3: Full high-temperature regime $T > T_c(\mathbb{Z}^d)$ for small $p > 0$ (Theorem 2B) and initial verification.**
  Downloaded `1401.6065.pdf` ([LS16], peer-reviewed) from arXiv and verified Lemma 2.1 (Eq. (2.5)): exponential decay of $F_{\mathrm{sup}}^{\mathrm{Ising}, \Lambda_n}$ uniform in torus size $n$ for all $\beta < \beta_c(d)$ in all $d \ge 1$. Combined [LS16, Lemma 2.1] with Theorem 2 and a $1$-site interior buffer $\widetilde{B}_v^\circ$ to prove Theorem 2B for all $d \in \{1, 2, 3\}$ and all $T > T_c(\mathbb{Z}^d)$. Completed `verify.py` covering Checks 1--7 in exact integer/`Fraction` and `python-flint` `arb` interval arithmetic.

- **07:40--07:48 UTC -- Precision tightenings across Theorems 1, 2, 2A, 2B, and 3.**
  Tightened seven technical points in `PROOF.md`:
  1. Defined $\mathrm{Exit}_n(x, l; z, \tau)$ in Lemma 2.3 explicitly on *active oriented infection paths* (requiring both $z_t \in A_t$ for all $l \le t \le \tau$ and Hypothesis (1) transitions), ensuring that the one-step wipe $\mathcal{W}_{U, t_m}$ ($A_{t_m + 1} \cap U = \emptyset$) directly excludes bad cubes in Case 2 and that all subpaths in Case 1 remain active and adapted.
  2. Replaced the fixed-$J$ Fatou step in Theorem 1(a)(3) and 1(b) with Tonelli's theorem on $\sum_{n=0}^\infty \mathbb{E}_{\mu_J^*}[M_n^2] = \sum_{n=0}^\infty O((2n+1)^{-d}) < \infty$ ($d \in \{2, 3\}$), proving both $\mu_J^*$-a.s. existence of $\bar m = \lim_{n \to \infty} M_n$ and $\bar m = 0$ $\mu_J^*$-a.s. without requiring translation invariance of $J$.
  3. Stated Theorem 2 uniformly over all admissible adapted families $(A_l)_{l \ge 0}$ conditioned on the full quenched bond environment $J \in \Omega_{\mathrm{good}}$ (determined by defect-bond locations via $B(J)$), matching Theorems 2A and 2B verbatim.
  4. Expressed $\mathcal{E}_{v, l}^{\mathrm{fail}} = (a) \cup ((a)^c \cap (b))$ in Theorem 2B strictly in terms of $\mathbb{Z}^d$-clocks inside $\widetilde{B}_v \times I_l$, ensuring $\mathcal{F}_{(l+1)L}$-measurability in the un-augmented filtration while using the torus embedding solely to bound $\mathbb{P}((a)^c \cap (b))$.
  5. Aligned overview scope remarks with the stated and verified dimension range $d \in \{1, 2, 3\}$ for Theorems 2 and 2B, corrected the Subcase 2b timing wording ("exits $B_n(x_j)$ by time $T$ or survives $H_n$ steps strictly before $T$"), stated explicit Borel measurability of $(\tilde{J}_{ij}, \tilde{h}_i^{\mathrm{ext}})$ in Theorem 3(b), and added the self-contained proof of $\eta_t^+ \Rightarrow \mu_J^+$, extremality/tail-triviality of $\mu_J^+$, and $\bar m = \mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ $\nu^+$-a.s.
  Re-verified `verify.py` in clean-room `-I -B -W error` and `-O` runs and refreshed `check_output.txt`.

## Opened Primary Sources (Exact Provenance)

| Citation | Local file / arXiv ID | Status | Byte size | SHA-256 |
|---|---|---|---|---|
| [GJL26] | `2606.21582v1.pdf` (`arXiv:2606.21582v1`) | Unrefereed preprint (background only; not used logically) | `3001762` | `86b2a0bfc596d70012648823881117049b7c74baf3f0051f86613f0d0192989a` |
| [CD18] | `1612.02620.pdf` (`arXiv:1612.02620v3`, Ann. Henri Poincaré **19**, 2018) | Peer-reviewed | `269106` | `2f686e82712c45c41f481c0c47db27ee70a819d1fc5276944cfb7d1cbbeb1828` |
| [LS16] | `1401.6065.pdf` (`arXiv:1401.6065v3`, J. Amer. Math. Soc. **29**, 2016) | Peer-reviewed | `1538992` | `8313312ff0133b57850e7f0f902c1885eccf83394212a3e12f5d6b104415b56b` |

## Verification Record

- `verify.py` passes clean-room isolated execution (`env -i` with standard system `PATH`, single-threaded `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, and `python3 -I -B -W error verify.py`) and optimized execution (`-O`) with exit status `0`, `0` bytes on stderr, byte-identical stdout matching `check_output.txt`, and final line `VERIFIED`.
- Passing an extra argument (`verify.py --extra`) exits with status `2` and `0` bytes on stdout.
- Static AST audit of `verify.py`: `0` `assert` statements, `0` `__debug__` references, `0` floating-point literals.
