# PC-90818: Rigorous Partial Results for the 2D Toric Code in a Parallel Field at Electric-Magnetic Self-Duality

## Result Summary (Partial Result)

For the exact $L \times L$ periodic square-lattice toric code Hamiltonian in a parallel magnetic field,
$$H_L(h_x, h_z) := -\sum_v A_v - \sum_p B_p - h_x \sum_e X_e - h_z \sum_e Z_e, \qquad H_L(h) := H_L(h, h),$$
with ground-state energy density $e(h_x, h_z) := \lim_{L \to \infty} \frac{1}{2 L^2} \min \operatorname{spec} H_L(h_x, h_z)$ (extended to $e(J_e, J_m, h_x, h_z)$ with star/plaquette couplings $J_e, J_m$), duality order parameter $m(h) := -\left.\frac{d}{dt}\right|_{t=0^+} e(h + t, h - t)$, stabilizer-duality order parameter $\delta_A(h) := -\left.\frac{d}{du}\right|_{u=0^+} e(1 + u, 1 - u, h, h)$, and topological-phase endpoint $h_*$, we prove four unconditional theorems (Theorems 1–4 in `PROOF.md`):

1. **Theorem 1 (Monotonicity, supermodularity, jump inequality, and Task condition 2 equivalence).** Finite-size monotonicity $e_{L_x, L_y}(\mathbf{g}) \ge e_{L_x', L_y'}(\mathbf{g})$ for $L_x \ge L_x' \ge 2$, $L_y \ge L_y' \ge 2$ and $\mathbf{g} \in (0, \infty)^4$; periodic-grid insertion submultiplicativity for $Z_{e_v}$ and $B_p$ at $t \ge 0$; GKS monotonicity and supermodularity (including $e(h_x, h_z) \ge e(h_x, 0) + e(0, h_z) + 1$ and $0 \le m(h) \le -\partial_1 e(h^+, 0) \le 1$); and for every $h > 0$,
   $$0 \le e_{\mathrm{diag}}'(h^-) - e_{\mathrm{diag}}'(h^+) \le 2 \min\!\left(m(h),\, \frac{\delta_A(h)}{h}\right).$$
   In particular, for every $h > 0$, two-variable Fréchet differentiability of $e(h_x, h_z)$ at $(h, h)$ holds if and only if $m(h) = 0$ (reducing Task condition 2 to $m(h_*) = 0$), and four-variable Fréchet differentiability of $e(J_e, J_m, h_x, h_z)$ at $(1, 1, h, h)$ holds if and only if $m(h) = \delta_A(h) = 0$.
2. **Theorem 2 (Entire topological phase $[0, h_*)$).** For every $h \in [0, h_*)$, $m(h) = \delta_A(h) = 0$, $e(J_e, J_m, h_x, h_z)$ is four-variable Fréchet differentiable at $(1, 1, h, h)$, all six basic local expectations in $\{A_v, B_p, X_{e_h}, X_{e_v}, Z_{e_h}, Z_{e_v}\}$ take the same values in every minimum-energy-density $\mathbb{Z}^2$-translation-invariant state, and $e_{\mathrm{diag}} \in C^{1,1}_{\mathrm{loc}}([0, h_*))$.
3. **Theorem 3 (Explicit high-field regime $[7/2, \infty)$).** For all $h \ge 7/2$ and all integers $L \ge 64$ (both odd and even), $E_1(L, h) - E_0(L, h) \ge 0.04332$ (with sharper per-interval constants in Table 1 of `PROOF.md`, and $E_1(L, h) - E_0(L, h) \ge 0.024506\, h$ for all $h \ge 15$ and $L \ge 8$; plus a positive uniform gap over all $L \ge 3$ and $h \ge 7/2$). The unique-gapped-ground-state property extends to an open neighborhood $U \subset (0, \infty)^4$ of $\{(1, 1, h, h) : h \ge 7/2\}$, yielding the strict upper bound $h_* < 7/2$, $e \in C^1(U)$, $m(h) = \delta_A(h) = 0$ for all $h \ge 7/2$, and $e_{\mathrm{diag}} \in C^{1,1}_{\mathrm{loc}}([7/2, \infty))$.
4. **Theorem 4 (Explicit small-field regime $|h_x| + |h_z| \le 10^{-5}$).** For all real $(h_x, h_z)$ with $|h_x| + |h_z| \le 10^{-5}$ and all integers $L \ge 36$, $E_4 - E_3 \ge 1.9774$ and $E_3 - E_0 \le 8(W_{\mathrm{tot}} + 1) L^2 e^{-\lfloor L/2 \rfloor / 2}$ with $W_{\mathrm{tot}} \le 0.000345$. Hence $5 \times 10^{-6} \le h_* < 7/2$.

**What remains open.** The full Task (conditions 1 and 2 together), the Milestone ($m(h) > 0$ on a nonempty open interval), the value of $m(h_*)$, and the full Beyond problem (sharpening to a single interval $(h_*, h_{**})$) are not resolved.

## Method

An exact Trotterization maps $H_{L_x, L_y}(\mathbf{g})$ to a 3D ferromagnetic $\mathbb{Z}_2$ gauge-Higgs model whose slab transfer matrices are real symmetric and positive semidefinite for all $L_x, L_y \ge 2$ (odd and even), giving Theorem 1 together with periodic-grid insertion submultiplicativity and GKS supermodularity. On $[0, h_*)$, combining the Bachmann–Michalakis–Nachtergaele–Sims spectral flow with Gibbs' variational principle, Golden–Thompson, and sparse $s = k(2 k^4 + 1)$ periodic-grid insertion yields Theorem 2. At large field, a staggered $t$-first partition-function purity bootstrap combines an analytic tail on $[15, \infty)$ (exact $L = 2$ Schur bound and exact four-vector $L = 4$ ansatz), certified exact-integer symmetry-sector single-anchor Schur-complement lower bounds on $L = 2$ and $L = 3$, and Krawczyk-certified Perron eigenvectors of a $414$-orbit ($D_6 \cong \mathbb{Z}_6 \rtimes \mathbb{Z}_2$-reduced) $\infty \times 6$ three-half-column Jastrow transfer matrix (using $e_{6, 6} \le \lim_{M \to \infty} e_{6M, 6}$) to prove Theorem 3. At small field, a self-contained 2D toric code word-algebra KAM proof with an exact planar-Eulerian hull bound, an extended block-diagonal class $D_{\mathrm{ext}}$, 12 certified ball-arithmetic steps, and an analytic tail induction proves Theorem 4. All numerical inequalities entering the proofs are certified in exact integer/rational arithmetic or FLINT/Arb real ball arithmetic (`python-flint`); floating-point routines are strictly heuristic.

## Files

- `PROOF.md`: Complete proof of Theorems 1–4, Table 1 of certified high-field intervals, computation link, relation to earlier work, and references.
- `verify.py`: Standalone Python 3 script reproducing every certified identity and inequality (ends with `VERIFIED`; exits `2` with empty stdout on any CLI argument).
- `check_output.txt`: Exact stdout captured from running `verify.py` with clean isolated flags.
- `README.md`: This summary.
- `log.md`: Dated UTC work log, source digests, failed attempts, and final replay summary.

## How to Run

Requires Python 3 (tested on 3.13) with `numpy`, `scipy`, and `python-flint` (tested on 0.9). Replace `python3` below with the interpreter carrying those packages if needed. From the directory containing `verify.py` (runtime approximately 6 minutes on 1 core):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

To verify `-O` optimization invariance and CLI-argument rejection:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -O -W error verify.py
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py --extra
```

Both normal and `-O` invocations exit `0` with empty stderr and output byte-identical to `check_output.txt`, ending with `VERIFIED`. The `--extra` invocation exits `2` with empty stdout.

## Sources

Opened and inspected in full text (arXiv PDFs converted via `pdftotext`):

- S. Bravyi, M. B. Hastings, and S. Michalakis, *J. Math. Phys.* **51**, 093512 (2010), doi:10.1063/1.3490195 — https://arxiv.org/pdf/1001.0344v1.pdf
- S. Bravyi and M. B. Hastings, *Commun. Math. Phys.* **307**, 609–627 (2011), doi:10.1007/s00220-011-1346-2 — https://arxiv.org/pdf/1001.4363v1.pdf
- S. Bachmann, S. Michalakis, B. Nachtergaele, and R. Sims, *Commun. Math. Phys.* **309**, 835–871 (2012), doi:10.1007/s00220-011-1380-0 — https://arxiv.org/pdf/1102.0842 (arXiv:1102.0842v2)
- W. De Roeck, V. Khemani, Y. Li, N. O'Dea, and T. Rakovszky, *PRX Quantum* **6**, 030330 (2025), doi:10.1103/7x71-8j7k — https://arxiv.org/pdf/2411.02384v3.pdf
- D. A. Yarotsky, *Commun. Math. Phys.* **261**, 799–819 (2006), doi:10.1007/s00220-005-1456-9 — https://arxiv.org/pdf/math-ph/0412040v1.pdf
- J. Vidal, S. Dusuel, and K. P. Schmidt, *Phys. Rev. B* **79**, 033109 (2009), doi:10.1103/PhysRevB.79.033109 — https://arxiv.org/pdf/0807.0487v4.pdf
- F. Wu, Y. Deng, and N. Prokof'ev, *Phys. Rev. B* **85**, 195104 (2012), doi:10.1103/PhysRevB.85.195104 — https://arxiv.org/pdf/1201.6409v2.pdf
- H. Tasaki, arXiv:2610.34330v2 (2026) — https://arxiv.org/pdf/2610.34330v2.pdf *(unrefereed preprint; context only, not relied upon logically)*
- T. Grover, arXiv:2611.07400v1 (2026) — https://arxiv.org/pdf/2611.07400v1.pdf *(unrefereed preprint; context only, not relied upon logically)*

Standard classical theorems invoked in their textbook forms without opening the original historical papers: GKS I and II inequalities (Griffiths 1967; Kelly and Sherman 1968), Golden–Thompson inequality (Golden 1965; Thompson 1965), Perron–Frobenius theorem, Lie–Trotter product formula, Courant–Fischer and Weyl eigenvalue inequalities, Gershgorin's circle theorem, Gibbs' variational principle, Hahn–Banach theorem, Banach contraction principle, and Banach–Alaoglu theorem. Historical model papers (Fradkin and Shenker 1979; Kitaev 2003) are cited as background context only and were not opened.

Tools used: autonomous AI agent for proof development and drafting; Python 3.13 with `numpy`, `scipy`, and `python-flint` 0.9 for numerical exploration and certified verification.
