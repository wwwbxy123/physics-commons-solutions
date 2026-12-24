# PC-90813: Partial Result (Weak-Coupling, Strong-Coupling, and Structural Theorems)

## Result

This package proves three rigorous theorems (a **partial result**) for the three-dimensional $\mathrm{SU}(4)$ staggered-fermion model of PC-90813:

1. **Weak coupling (Theorem 1):** For $U_- = 10^{-22}$ and all even $L \ge 4$, $Z_L(z) \ne 0$ on the complex disk $|z| < U_-$, and $L^{-3}\log Z_L(z)$ converges locally uniformly to a holomorphic function $f(z)$. For every real $U \in [0, U_-)$, regularity **(R)**, clustering **(C)** (with uniform $O_k(R^{-3/2})$ decay), and the massless Dirac condition **(D)** hold, with a single real-analytic wavefunction renormalization $\zeta(U) \in [9/20, 25/12]$ satisfying $\zeta(0) = 1$, $\zeta(-U) = \zeta(U)$, and $\limsup_{L \to \infty} |x|^2 |G_{L, U}(x) - \zeta(U) G_{L, 0}(x)| \le C_U (1 + |x|)^{-1/4}$ for all $x \in \mathbb{Z}^3 \setminus \{0\}$.
2. **Strong coupling (Theorem 2):** For $U_+ = 319/50 = 6.38$, $L_0 = 10000$, and $r_\alpha = 20001/20000$, $Z_L(z) \ne 0$ for all even $L \ge L_0$ and all complex $|z| \ge U_+ / r_\alpha$ (where $U_+ / r_\alpha \le 6.379682$), and $L^{-3}\log(z^{-L^3} Z_L(z))$ converges uniformly on $\{|z| \ge U_+\}$ to a function holomorphic in $w = z^{-1}$ on $\{|w| < r_\alpha / U_+\} \supset \{|w| \le 1 / U_+\}$ (hence holomorphic in $z^{-1}$ on $\{|z| > U_+ / r_\alpha\}$). For every real $U \in [U_+, \infty)$, **(R)** and the symmetric massive condition **(S)** hold with $m(U) \ge \log(U / U_+) + \log(r_\alpha)$ ($\log r_\alpha \ge 0.0000499987$). This improves the strong-coupling threshold from $|U| \ge 213$ in the problem statement to $|U| \ge 6.38$ (a factor greater than $33$).
3. **Unconditional structure (Theorem 3):** For all $U \ge 0$, existence and continuity of the thermodynamic free energy $f(U)$ (agreeing with open boundary conditions for $U > 0$), convexity of $t \mapsto f(e^t)$, convergence $\rho_L(U) \to U f'(U)$ at all differentiability points, and equivalence of monomer-density continuity at $U_c$ with differentiability of $f$ at $U_c$; exact link-plane reflection positivity of the Hubbard–Stratonovich Ising measure $\mu_{L, U}$ for all even $L \ge 2$, giving $\det(M_L + \sqrt{U}\operatorname{diag}(\sigma))^2 \le \det(M_L + \sqrt{U} I)^2$ and $\max(f(0), \log U) \le f(U) \le \int_{[-\pi,\pi]^3} \frac{d^3 k}{(2\pi)^3}\log(U + \sum_\alpha \sin^2 k_\alpha) \le \log(U + 3/2)$; positivity of $\langle \bar u_x u_x \bar u_y u_y \rangle_{L, U}$ and $\langle \bar u_x u_x \bar d_y d_y \rangle_{L, U}$ and equivalence of the Milestone limit with vanishing spontaneous magnetization of $\mu_{L, U}$ for all $U > 0$; exact parity symmetry $Z_L(-z) = Z_L(z)$, verification of $Z_2(U)$, and exact dualities $z^{L^3} Z_L(c_L^2 / z) = c_L^{L^3} Z_L(z)$ for $L \in \{2, 4\}$ ($c_2 = 3$, $c_4 = 3/2$); and mutual exclusivity of **(D)** and **(S)**, giving $10^{-22} \le U_D \le U_S \le 6.38$.

**Open parts not proved:** The full **Task** remains open on $[10^{-22}, 6.38)$ (which contains the numerical critical point $U_c = 0.943(2)$ of [AC16a]). The **Milestone** is proved on $(0, 10^{-22}) \cup [6.38, \infty)$ but remains open on $[10^{-22}, 6.38)$ (hence is not claimed). The **Beyond** problem ($U_B > 0$) remains open.

## Method

- **Theorem 1** uses a heat-kernel multiscale fermionic renormalization group on an extended Grassmann algebra carrying discrete-derivative labels, with single-scale bounds proved from the tree formula of Salmhofer and Wieczerkowski [SW00]. Exact lattice shift, axis-reversal, axis-swap, and $\mathrm{SU}(4)$ symmetries classify all invariant quadratic kernels on finite $\Lambda_L$, and an explicit finite-volume matrix Chebyshev factorization isolates a single isotropic renormalization $\delta z_j$ per scale. The two-point function is tracked with a running scalar source renormalization $a_j$ and doubly-pinned norms with weight $(1 + d_L)^{1/4}$; clustering follows from the same weighted cumulant bounds without a shift.
- **Theorem 2** expands $(\det M_B)^2$ into pairs of cycle-dimer covers and splits their union multigraph into purely vertex-disjoint polymers. Dimers ($|V| = 2$) and plaquettes ($|V| = 4$) are counted exactly; polymers of size $\ge 6$ are bounded by an injective sequential exploration controlled by an explicit $6 \times 6$ Ihara–Bass non-backtracking generating function, a monotone left-Riemann integral bound with a finite-$L$ Poisson-summation error for all even $L \ge 10000$, and a certified exact rational 2D post-fixed point, then fed into the Scott–Sokal induction and the Fernández–Procacci cluster-expansion criterion [FP07].
- **Theorem 3** establishes reflection positivity via a polynomial Cauchy–Binet determinant identity and maximizes $\det(M_L + \sqrt{U}\operatorname{diag}(\sigma))^2$ via iterated link-plane reflections across contiguous slice runs; the thermodynamic limit compares antiperiodic and open boundary conditions using a matching expansion of $\det(X + Y)$, Hölder's inequality, and separated-cube packing.

## Files

- `PROOF.md` — Complete statements, self-contained proofs of Theorems 1–3, verification mapping, and relation to earlier work.
- `verify.py` — Standalone certified verification script (exact integer/rational arithmetic, `sympy`, and `python-flint` `arb` at 60 decimal digits; no floats, no `assert` statements; exits `2` with empty stdout on any CLI argument; prints `VERIFIED` on success and `NOT VERIFIED` on failure).
- `check_output.txt` — Exact stdout produced by running `verify.py`.
- `README.md` — This overview, reproduction instructions, and sources list.
- `log.md` — Dated UTC work log, prior-art checks, failed or abandoned attempts, verification runs, and SHA-256 digests of opened source PDFs and the problem statement.

## How to Run

Requires Python 3 (tested on Python 3.13.18) with `python-flint` (tested on 0.9.0) and `sympy` (tested on 1.14.0). From this directory, substitute your `python3` binary with those packages installed and run (runtime is roughly 100–130 seconds on one CPU thread):

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

Running the same command with `-O` produces byte-identical output and empty stderr; passing any argument (for example `verify.py --extra`) exits with status `2` and empty stdout.

## Sources

- [AC15] V. Ayyar and S. Chandrasekharan, *Massive fermions without fermion bilinear condensates*, Phys. Rev. D **91**, 065035 (2015), doi:10.1103/PhysRevD.91.065035, arXiv:1410.6474v1 — https://arxiv.org/abs/1410.6474
- [AC16a] V. Ayyar and S. Chandrasekharan, *Origin of fermion masses without spontaneous symmetry breaking*, Phys. Rev. D **93**, 081701 (2016), doi:10.1103/PhysRevD.93.081701, arXiv:1511.09071v1 — https://arxiv.org/abs/1511.09071
- [AC16b] V. Ayyar and S. Chandrasekharan, *Fermion masses through four-fermion condensates*, J. High Energy Phys. **10** (2016) 058, doi:10.1007/JHEP10(2016)058, arXiv:1606.06312v1 — https://arxiv.org/abs/1606.06312
- [FG26] S. Fabbri and L. Goller, *Chiral Long-Range Order in three Euclidean Lattice Gross–Neveu Models*, arXiv:2606.13075v3 (2026) — https://arxiv.org/abs/2606.13075 (unrefereed preprint; background only)
- [FP07] R. Fernández and A. Procacci, *Cluster expansion for abstract polymer models. New bounds from an old approach*, Commun. Math. Phys. **274**, 123–140 (2007), doi:10.1007/s00220-007-0279-2, arXiv:math-ph/0605041v2 — https://arxiv.org/abs/math-ph/0605041
- [GM09] A. Giuliani and V. Mastropietro, *The Two-Dimensional Hubbard Model on the Honeycomb Lattice*, Commun. Math. Phys. **293**, 301–346 (2009; print issue 2010), doi:10.1007/s00220-009-0910-5, arXiv:0811.1881v2 — https://arxiv.org/abs/0811.1881
- [Gr26] T. Grover, *Extensions of the Haldane gap proof: higher dimensions, near degeneracy, fermions and tensor-network states*, arXiv:2611.07400v1 (2026) — https://arxiv.org/abs/2611.07400 (unrefereed preprint; background only)
- [SW00] M. Salmhofer and C. Wieczerkowski, *Positivity and Convergence in Fermionic Quantum Field Theory*, J. Stat. Phys. **99**, 557–586 (2000), doi:10.1023/a:1018661110470, arXiv:math-ph/9909002v1 — https://arxiv.org/abs/math-ph/9909002
